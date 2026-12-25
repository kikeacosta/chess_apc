"""Index a month of Lichess broadcast games (one row per game, one row per ply).

Usage:  python py/mq_lichess_index.py ROOT 2026-11 [workers=6]
Input   ROOT/raw/lichess_broadcast/lichess_db_broadcast_<month>.pgn.zst
Output  ROOT/data/move_quality_pilot/lichess_<month>_games.csv
        ROOT/data/move_quality_pilot/lichess_<month>_plies.csv.gz
            (ply 1 = White's first move; eval is after the move, White's view)
"""
import csv, gzip, io, re, sys
from multiprocessing import Pool
from pathlib import Path
from compression import zstd   # standard library from Python 3.14

TAG = re.compile(r'^\[(\w+) "(.*)"\]$')
# One token at a time: comment, variation bracket, NAG, move number, result or move. A move can be
# followed by several comments ("Inaccuracy. h4 was best." comes before the clock).
TOKEN = re.compile(r'\{[^}]*\}|[()]|\$\d+|\d+\.+|1-0|0-1|1/2-1/2|\*|[^\s{}()]+')
EVAL = re.compile(r'\[%eval (#?)(-?[\d.]+)')
CLK = re.compile(r'\[%clk (\d+):(\d+):(\d+)')
KEEP = ["Event", "Round", "White", "Black", "Result", "WhiteElo", "BlackElo", "WhiteFideId",
        "BlackFideId", "TimeControl", "Variant", "UTCDate", "Date", "BroadcastName", "GameURL"]


def parse(job):
    """[(lid, tag lines, movetext), ...] -> (games CSV text, gzipped plies CSV)"""
    fg, fp = io.StringIO(newline=""), io.StringIO(newline="")
    wg, wp, n_eval = csv.writer(fg), [], 0
    for lid, tag_lines, text in job:
        tags = dict(m.groups() for m in map(TAG.match, tag_lines) if m)
        plies, depth = [], 0        # each ply: [san, cp, mate, clk]
        for t in TOKEN.findall(text):
            c = t[0]
            if c == "{":
                if depth or not plies:
                    continue
                e, k = EVAL.search(t), CLK.search(t)
                if e:
                    plies[-1][1:3] = ("", e[2]) if e[1] else (round(float(e[2]) * 100), "")
                if k:
                    plies[-1][3] = 3600 * int(k[1]) + 60 * int(k[2]) + int(k[3])
            elif c == "(":
                depth += 1
            elif c == ")":
                depth -= 1
            elif not depth and (c in "KQRBNO" or c in "abcdefgh"):
                plies.append([t, "", "", ""])
        ne = sum(p[1] != "" or p[2] != "" for p in plies)
        n_eval += ne > 0
        wg.writerow([lid] + [tags.get(k, "") for k in KEEP] + [len(plies), ne, sum(p[3] != "" for p in plies)])
        wp.extend(f"{lid},{i},{s.rstrip('?!')},{cp},{mate},{clk}\n" for i, (s, cp, mate, clk) in enumerate(plies, 1))
    return fg.getvalue(), gzip.compress("".join(wp).encode(), 3), len(job), n_eval


def jobs(src, size=1000):
    job, tag_lines, lid = [], [], 0
    with zstd.open(src, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line.startswith("["):
                tag_lines.append(line)
            elif line:
                lid += 1
                job.append((lid, tag_lines, line)); tag_lines = []
                if len(job) == size:
                    yield job; job = []
    if job:
        yield job


if __name__ == "__main__":
    root, month = Path(sys.argv[1]), sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    src = root / "raw/lichess_broadcast" / f"lichess_db_broadcast_{month}.pgn.zst"
    out = root / "data/move_quality_pilot"
    out.mkdir(parents=True, exist_ok=True)
    n = ne = 0
    with (Pool(workers) as pool, open(out / f"lichess_{month}_games.csv", "w", newline="", encoding="utf-8") as fg,
          open(out / f"lichess_{month}_plies.csv.gz", "wb") as fp):
        csv.writer(fg).writerow(["lid"] + KEEP + ["n_ply", "n_eval", "n_clk"])
        fp.write(gzip.compress(b"lid,ply,san,cp,mate,clk\n"))
        for g, p, k, e in pool.imap(parse, jobs(src)):   # gzip members can be concatenated
            fg.write(g); fp.write(p); n += k; ne += e
    print(f"{n} games, {ne} with evals")
