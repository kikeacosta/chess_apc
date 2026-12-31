"""Moves of the Lumbra games drawn by R/mq_lumbra_sample.R, checked for legality, in batches for py/mq_panel_eval.py.

Usage:  python py/mq_lumbra_games.py ROOT ARCHIVES [FOLDER=move_quality_lumbra]     (ARCHIVES = folder with
        LumbrasGigabase_OTB_<period>.7z; FOLDER = move_quality_lumbra_2015 for the games of R/mq_lumbra_sample_2015.R)
Input   ROOT/data/move_quality_lumbra/id_<period>.txt   (DeduplicatorId, order)
Output  ROOT/data/move_quality_lumbra/moves/batch_NNNNN.csv.gz and dropped.csv, as py/mq_panel_games.py
        theory_ply is left empty: it needs a reference set that covers all the years, and the engine does not use it.
The archives are read as a stream: nothing is unpacked to disk. One process per archive.
"""
import csv, gzip, io, subprocess, sys, time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path
import chess
sys.path.insert(0, str(Path(__file__).parent))
from mq_panel_games import SIZE, low_priority, tokens

TAR = r"C:\Windows\System32\tar.exe"


def games(stream):
    """(tags as a dict, movetext) of each game"""
    tag, body = {}, []
    for raw in stream:
        x = raw.decode("utf-8", errors="replace").strip()
        if x.startswith("[") and x.endswith('"]'):
            if body:
                yield tag, " ".join(body); tag, body = {}, []
            k, _, v = x[1:-2].partition(' "'); tag[k] = v
        elif x:
            body.append(x)
    if tag:
        yield tag, " ".join(body)


def period(job):
    root, arch, p = job; low_priority()
    with open(root / f"id_{p}.txt") as f:
        want = {k: int(v) for k, v in (x.split() for x in f)}
    out, bad = [], []
    proc = subprocess.Popen([TAR, "-xOf", str(arch / f"LumbrasGigabase_OTB_{p}.7z")], stdout=subprocess.PIPE, bufsize=1 << 20)
    for tag, body in games(proc.stdout):
        order = want.pop(tag.get("DeduplicatorId"), None)
        if order is None:
            continue
        gid = "L" + tag["DeduplicatorId"]
        if "FEN" in tag:
            bad.append((order, gid, "starts from a set position")); continue
        board, uci = chess.Board(), []
        try:
            for m in tokens(body):
                x = board.push_san(m)
                if not x:
                    raise ValueError("move missing")
                uci.append(x.uci())
        except ValueError as e:
            bad.append((order, gid, f"half-move {len(uci) + 1}: {e}"[:80])); continue
        if len(uci) < 39:
            bad.append((order, gid, "short")); continue
        out.append((order, gid, len(uci), "", board.result() if board.is_game_over() else "", " ".join(uci)))
    if proc.wait():
        raise SystemExit(f"tar failed on {p}")
    return out, bad + [(o, "L" + k, "not found") for k, o in want.items()]


if __name__ == "__main__":
    t0 = time.time(); root = Path(sys.argv[1]) / "data" / (sys.argv[3] if len(sys.argv) > 3 else "move_quality_lumbra"); arch = Path(sys.argv[2])
    out = root / "moves"; out.mkdir(exist_ok=True)
    jobs = [(root, arch, f.stem[3:]) for f in sorted(root.glob("id_*.txt"))]
    batches, dropped = defaultdict(list), []
    with Pool(len(jobs)) as p:
        for g, bad in p.imap_unordered(period, jobs):
            dropped += bad
            for r in g:
                batches[(r[0] - 1) // SIZE + 1].append(r)
    for b, rows in batches.items():
        buf = io.StringIO(newline=""); w = csv.writer(buf, lineterminator="\n")
        w.writerow(["order", "game_id", "n_ply", "theory_ply", "over", "moves"]); w.writerows(sorted(rows))
        (out / f"batch_{b:05d}.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(), 6))
    with open(out / "dropped.csv", "w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerows([["order", "game_id", "reason"]] + sorted(dropped))
    print(f"END {sum(map(len, batches.values()))} games in {len(batches)} batches, {len(dropped)} dropped, {time.time() - t0:.0f}s;",
          Counter(x[2].split(":")[0].split(" ")[0] for x in dropped))
