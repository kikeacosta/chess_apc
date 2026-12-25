"""Moves of the panel games, checked for legality, and where each game leaves opening theory.

Usage:  python py/mq_panel_games.py ROOT [--workers 6]
Input   ROOT/data/move_quality_panel/{sample,reference}.csv.gz  (R/mq_panel_sample.R)
        ROOT/raw/twic/twicNNNNg.zip
Output  ROOT/data/move_quality_panel/games.csv.gz   order, check, game_id, n_ply, theory_ply, moves (UCI)
        ROOT/data/move_quality_panel/dropped.csv    games not found or with an illegal move

theory_ply = first position (number of half-moves played, 10 or more) that occurs in fewer than
5 reference games other than the game itself. The reference has the same number of games from every
year, so the filter is equally strict in 2012 and 2026. A position is identified by the moves
each side has played, in any order, which also catches transpositions.
"""
import argparse, csv, gzip, hashlib, re, time, zipfile
from array import array
from collections import Counter, defaultdict
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import chess

LO, HI, KNOWN = 10, 60, 5
KEY = ("white", "black", "round", "event")


def norm(s):
    return re.sub(r"\s+", " ", (s or "").replace("\ufffd", "?")).strip()


@lru_cache(maxsize=None)
def h(side, san):
    return int.from_bytes(hashlib.blake2b(f"{side}{san}".encode(), digest_size=8).digest(), "little")


def tokens(text):
    text = re.sub(r"\{[^}]*\}|;[^\n]*|\$\d+", " ", text)
    while "(" in text:
        new = re.sub(r"\([^()]*\)", " ", text)
        if new == text:
            break
        text = new
    out = []
    for t in text.split():
        t = re.sub(r"^\d+\.+", "", t).rstrip("+#!?")
        if t in ("1-0", "0-1", "1/2-1/2", "*"):
            break
        if t:
            out.append(t.replace("0-0-0", "O-O-O").replace("0-0", "O-O"))
    return out


def issue(job):
    root, n, want = job          # want: key -> [(game_id, result, in_sample, in_reference)]
    z = zipfile.ZipFile(Path(root) / f"raw/twic/twic{n}g.zip")
    txt = z.read(next(x for x in z.namelist() if x.lower().endswith(".pgn"))).decode("utf-8", errors="replace")
    games, cols, seen = {}, defaultdict(lambda: array("Q")), {}
    for chunk in re.split(r"(?=^\[Event )", txt.replace("\r\n", "\n"), flags=re.M):
        tag = {k: norm(v) for k, v in re.findall(r'^\s*\[(\w+) "(.*)"\]\s*$', chunk, flags=re.M)}
        for gid, result, s, r in want.get(tuple(tag.get(x, "") for x in ("White", "Black", "Round", "Event")), ()):
            if tag.get("Result") == result:
                seen[gid] = (s, r, "FEN" in tag, re.sub(r"^\s*\[.*\]\s*$", "", chunk, flags=re.M))
    for gid, (s, r, fen, body) in seen.items():
        san, x, hs = tokens(body), 0, array("Q")
        for i, m in enumerate(san[:HI]):
            x = (x + h(i % 2, m)) & 0xFFFFFFFFFFFFFFFF
            if i + 1 >= LO:
                hs.append(x)
        if r:
            for k, v in enumerate(hs):
                cols[k].append(v)
        if s:
            board, uci, err = chess.Board(), [], "starts from a set position" if fen else ""
            try:
                for m in san if not fen else []:
                    uci.append(board.push_san(m).uci())
            except ValueError as e:
                err = f"half-move {len(uci) + 1}: {e}"[:80]
            games[gid] = (" ".join(uci), len(uci), err, hs, r)
    return games, dict(cols)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(); d = a.root / "data/move_quality_panel"; t0 = time.time()
    read = lambda f: list(csv.DictReader(gzip.open(d / f, "rt", encoding="utf-8", newline="")))
    sample, ref = read("sample.csv.gz"), read("reference.csv.gz")
    inref = {r["game_id"] for r in ref}; insample = {r["game_id"] for r in sample}
    want = defaultdict(lambda: defaultdict(list))
    for r in sample + [r for r in ref if r["game_id"] not in insample]:
        g = r["game_id"]
        want[int(r["issue"])][tuple(norm(r[k]) for k in KEY)].append((g, r["result"], g in insample, g in inref))
    games, cols = {}, defaultdict(lambda: array("Q"))
    with Pool(a.workers) as p:
        for g, c in p.imap_unordered(issue, [(str(a.root), n, dict(w)) for n, w in sorted(want.items())], chunksize=4):
            games.update(g)
            for k, v in c.items():
                cols[k].extend(v)
    print(f"{len(cols[0])} of {len(ref)} reference games read, {time.time() - t0:.0f}s", flush=True)
    theory, active = {}, {g: v for g, v in games.items() if not v[2]}
    for k in range(HI - LO + 1):
        n = Counter(cols.get(k, ()))
        for g in [g for g, v in active.items() if k >= len(v[3]) or n[v[3][k]] - v[4] < KNOWN]:
            theory[g] = LO + k; del active[g]
    theory.update({g: HI for g in active})
    bad, ok, year = [], 0, defaultdict(list)
    with gzip.open(d / "games.csv.gz", "wt", encoding="utf-8", newline="") as f:
        w = csv.writer(f); w.writerow(["order", "check", "game_id", "n_ply", "theory_ply", "moves"])
        for r in sample:
            g = games.get(r["game_id"])
            if g is None or g[2]:
                bad.append([r["order"], r["game_id"], r["issue"], g[2] if g else "not found"]); continue
            w.writerow([r["order"], r["check"], r["game_id"], g[1], theory[r["game_id"]], g[0]]); ok += 1
            year[r["year"]].append((theory[r["game_id"]], abs((g[1] + 1) // 2 - int(r["n_moves"])) > 1))
    with open(d / "dropped.csv", "w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerows([["order", "game_id", "issue", "reason"]] + bad)
    print(f"END {ok} games written, {len(bad)} dropped, {time.time() - t0:.0f}s; reasons:", Counter(b[3].split(":")[0].split(" ")[0] for b in bad))
    for y in sorted(year):
        v = [x[0] for x in year[y]]
        print(y, f"{len(v)} games, leave theory after {sum(v) / len(v) / 2:.1f} moves on average, "
                 f"{100 * sum(x > 18 for x in v) / len(v):.0f}% after move 9; {sum(x[1] for x in year[y])} with a different length than twic_games")
