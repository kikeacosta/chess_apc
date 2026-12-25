"""Moves of the panel games, checked for legality, and where each game leaves opening theory.

Usage:  python py/mq_panel_games.py ROOT [--workers 6] [--first N] [--out moves]
Input   ROOT/data/move_quality_panel/{sample,extension,reference}.csv.gz  (R/mq_panel_sample.R and
        R/mq_panel_extend.R; the extension is optional)
        ROOT/raw/twic/twicNNNNg.zip
Output  ROOT/data/move_quality_panel/moves/batch_NNNNN.csv.gz   order, game_id, n_ply, theory_ply, over
        (result if the game ends on the board), moves (UCI); 200 games per file, in the frozen order
        ROOT/data/move_quality_panel/moves/dropped.csv          games not found or with an illegal move

theory_ply = first position (number of half-moves played, 10 or more) that occurs in fewer than
5 reference games other than the game itself. The reference has the same number of games from every
year, so the filter is equally strict in 2012 and 2026. A position is identified by the moves
each side has played, in any order, which also catches transpositions.

Two passes over the zips: the first counts the positions of the reference games and keeps only the
known ones, the second replays the panel games. Only the moves of the panel games stay in memory.
"""
import argparse, csv, ctypes, gzip, hashlib, io, os, re, time, zipfile
from array import array
from collections import Counter, defaultdict
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import chess

LO, HI, KNOWN, SIZE = 10, 60, 5, 200
GAME = re.compile(r"(?=^\[Event )", re.M)
TAG = re.compile(r'^\s*\[(White|Black|Round|Event|Result|FEN) "(.*)"\]\s*$', re.M)
TAGS = re.compile(r"^\s*\[.*\]\s*$", re.M)
NOISE, VARIATION, NUMBER = re.compile(r"\{[^}]*\}|;[^\n]*|\$\d+"), re.compile(r"\([^()]*\)"), re.compile(r"\b\d+\.+")
END = {"1-0", "0-1", "1/2-1/2", "*"}


def norm(s):
    return " ".join((s or "").replace("\ufffd", "?").split())


@lru_cache(maxsize=None)
def h(side, san):
    return int.from_bytes(hashlib.blake2b(f"{side}{san}".encode(), digest_size=8).digest(), "little")


def tokens(text):
    text = NOISE.sub(" ", text)
    while "(" in text:
        new = VARIATION.sub(" ", text)
        if new == text:
            break
        text = new
    out = []
    for t in NUMBER.sub(" ", text).split():
        t = t.rstrip("+#!?")
        if t in END:
            break
        if t:
            out.append(t.replace("0-0-0", "O-O-O").replace("0-0", "O-O") if t[0] == "0" else t)
    return out


def hashes(san):
    """One hash per position from half-move LO to HI: the sum of the hashes of the moves played"""
    x, out = 0, []
    for i, m in enumerate(san[:HI]):
        x = (x + h(i % 2, m)) & 0xFFFFFFFFFFFFFFFF
        if i + 1 >= LO:
            out.append(x)
    return out


def found(root, n, rows):
    """{game_id: (order, starts from a given position?, movetext)}. A game printed twice in an issue counts
    once, with its last text. `rows` = lines of game_id, order, result, white, black, round, event"""
    want, seen = defaultdict(list), {}
    for r in rows.split("\n"):
        gid, order, result, *key = r.split("\t")
        want[tuple(key)].append((gid, int(order), result))
    z = zipfile.ZipFile(Path(root) / f"raw/twic/twic{n}g.zip")
    txt = z.read(next(x for x in z.namelist() if x.lower().endswith(".pgn"))).decode("utf-8", errors="replace")
    for chunk in GAME.split(txt.replace("\r\n", "\n")):
        tag = dict(TAG.findall(chunk))
        for gid, order, result in want.get(tuple(norm(tag.get(x)) for x in ("White", "Black", "Round", "Event")), ()):
            if norm(tag.get("Result")) == result:
                seen[gid] = (order, "FEN" in tag, TAGS.sub("", chunk))
    return seen, [(o, g, "not found") for v in want.values() for g, o, _ in v if g not in seen]


def reference(job):
    """Pass 1: one array of position hashes per half-move, and the number of games read"""
    cols, (seen, _) = defaultdict(lambda: array("Q")), found(*job)
    for _, _, body in seen.values():
        for k, v in enumerate(hashes(tokens(body))):
            cols[k].append(v)
    return dict(cols), len(seen)


def low_priority():
    if os.name == "nt":
        ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x00004000)   # below normal


def init(known, inref):
    global KNOWN_POS, INREF
    KNOWN_POS, INREF = known, inref; low_priority()


def panel(job):
    """Pass 2: games of one TWIC issue as (order, game_id, n_ply, theory_ply, over, moves), and the dropped"""
    out, (seen, bad) = [], found(*job)
    for gid, (order, fen, body) in seen.items():
        if fen:
            bad.append((order, gid, "starts from a set position")); continue
        san, board, uci = tokens(body), chess.Board(), []
        try:
            for m in san:
                x = board.push_san(m)
                if not x:                    # "--": TWIC lacks a move, and Stockfish quits on it
                    raise ValueError("move missing")
                uci.append(x.uci())
        except ValueError as e:
            bad.append((order, gid, f"half-move {len(uci) + 1}: {e}"[:80])); continue
        theory, hs = HI, hashes(san)
        for k in range(HI - LO + 1):
            if k >= len(hs) or KNOWN_POS[k].get(hs[k], 0) - (gid in INREF) < KNOWN:
                theory = LO + k; break
        out.append((order, gid, len(uci), theory, board.result() if board.is_game_over() else "", " ".join(uci)))
    return out, bad


def by_issue(root, files, first=10**9):
    """One job per TWIC issue. Games travel as text: a dictionary per game would take over 1 GB."""
    want = defaultdict(list)
    for f in files:
        with gzip.open(f, "rt", encoding="utf-8", newline="") as x:
            for r in csv.DictReader(x):
                if int(r.get("order") or 0) > first:
                    break
                want[int(r["issue"])].append("\t".join([r["game_id"], r.get("order") or "0", r["result"],
                                                        *(norm(r[k]) for k in ("white", "black", "round", "event"))]))
    return [(str(root), n, "\n".join(want.pop(n))) for n in sorted(want)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--first", type=int, default=10**9); ap.add_argument("--out", default="moves")
    a = ap.parse_args(); d = a.root / "data/move_quality_panel"; t0 = time.time()
    out = d / a.out; out.mkdir(exist_ok=True)

    jobs = by_issue(a.root, [d / "reference.csv.gz"])
    inref = frozenset(r.split("\t", 1)[0] for j in jobs for r in j[2].split("\n"))
    cols, n = defaultdict(lambda: array("Q")), 0
    with Pool(a.workers, low_priority) as p:
        for c, m in p.imap_unordered(reference, jobs, chunksize=4):
            n += m
            for k, v in c.items():
                cols[k].extend(v)
    # One half-move at a time: counting all of them together takes several GB.
    known = [{x: c for x, c in Counter(cols.pop(k, ())).items() if c >= KNOWN} for k in range(HI - LO + 1)]
    print(f"{n} of {len(inref)} reference games read, {sum(map(len, known))} known positions, {time.time() - t0:.0f}s", flush=True)

    jobs = by_issue(a.root, [f for f in (d / "sample.csv.gz", d / "extension.csv.gz") if f.exists()], a.first)
    size = Counter((int(r.split("\t", 2)[1]) - 1) // SIZE + 1 for j in jobs for r in j[2].split("\n"))
    waiting, dropped, ok = defaultdict(list), [], 0       # games wait only until their batch is complete
    with Pool(a.workers, init, (known, inref)) as p:
        for games, bad in p.imap_unordered(panel, jobs, chunksize=4):
            dropped += bad; touched = set()
            for g in games:
                b = (g[0] - 1) // SIZE + 1; waiting[b].append(g); touched.add(b)
            for g in bad:
                b = (g[0] - 1) // SIZE + 1; size[b] -= 1; touched.add(b)
            for b in touched:
                if len(waiting[b]) == size[b]:
                    rows = sorted(waiting.pop(b)); ok += len(rows)
                    buf = io.StringIO(newline=""); w = csv.writer(buf, lineterminator="\n")
                    w.writerow(["order", "game_id", "n_ply", "theory_ply", "over", "moves"]); w.writerows(rows)
                    (out / f"batch_{b:05d}.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(), 6))
    assert not waiting, f"{len(waiting)} batches incomplete"
    with open(out / "dropped.csv", "w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerows([["order", "game_id", "reason"]] + sorted(dropped))
    print(f"END {ok} games in {len(size)} batches, {len(dropped)} dropped, {time.time() - t0:.0f}s; reasons:",
          Counter(x[2].split(":")[0].split(" ")[0] for x in dropped))
