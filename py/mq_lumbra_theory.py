"""Where each game leaves opening theory, with one reference for both sources (Lumbra 1995-2014 and TWIC 2012-2026).

Usage:  python py/mq_lumbra_theory.py ROOT [twic_step=3] [FOLDER=move_quality_lumbra]
        (every twic_step-th TWIC batch; 1 = all. With FOLDER = move_quality_lumbra_2015 the Lumbra games of 2015-2025 are
        added, as source lumbra15, and the results go to that folder: the ones of 1995-2014 are not touched)
Same rule as py/mq_panel_games.py: first position, from half-move 10, seen in fewer than 5 other reference games. The
reference has the same number of games from every year 1995-2026 (half from each source in 2012-2014), about as many in
all as the one used for TWIC alone (half from each source in 2012-2025 with the games of 2015-2025), and is taken from the evaluated games. Moves are compared as UCI.
Output  ROOT/data/FOLDER/theory/{lumbra,lumbra15,twic}/moves/batch_NNNNN.csv.gz   game_id, theory_ply
"""
import csv, gzip, sys, time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from mq_panel_games import HI, KNOWN, LO, hashes

PER_YEAR = 1600


def rows(f):
    with gzip.open(f, "rt", encoding="utf-8", newline="") as x:
        return [(r["game_id"], r["moves"].split(" ", HI)[:HI]) for r in csv.DictReader(x)]


def ref(job):
    f, ids = job
    return [(g, hashes(m)) for g, m in rows(f) if g in ids]


def init(known, inref):
    global K, R
    K, R = known, inref


def theory(job):
    f, dst = job; out = ["game_id,theory_ply"]
    for g, m in rows(f):
        hs, t = hashes(m), HI
        for k in range(HI - LO + 1):
            if k >= len(hs) or K[k].get(hs[k], 0) - (g in R) < KNOWN:
                t = LO + k; break
        out.append(f"{g},{t}")
    dst.write_bytes(gzip.compress(("\n".join(out) + "\n").encode(), 4))
    return t


if __name__ == "__main__":
    t0 = time.time(); data = Path(sys.argv[1]) / "data"; step = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    L, T = data / "move_quality_lumbra", data / "move_quality_panel"
    files = {"lumbra": [L / "moves" / f.name for f in sorted((L / "evals_1000_back").glob("batch_*.csv.gz"))],
             "twic": [T / "moves" / f.name for f in sorted((T / "evals_1000_back").glob("batch_*.csv.gz"))[::step]]}
    O = data / (sys.argv[3] if len(sys.argv) > 3 else "move_quality_lumbra"); more = O != L; last = 2025 if more else 2014
    if more:
        files["lumbra15"] = [O / "moves" / f.name for f in sorted((O / "evals_1000_back").glob("batch_*.csv.gz"))]
    pool_ = defaultdict(list)
    for src, d, names in [("lumbra", L, ["sample"]), ("twic", T, ["sample", "extension"])] + [("lumbra15", O, ["sample"])] * more:
        have = {int(f.name[6:11]) for f in files[src]}
        for n in names:
            with gzip.open(d / f"{n}.csv.gz", "rt", encoding="utf-8", newline="") as x:
                for r in csv.DictReader(x):
                    b = (int(r["order"]) - 1) // 200 + 1
                    if b in have:
                        pool_[(int(r["year"]), src)].append((r["game_id"], b))
    need, inref = defaultdict(set), set()
    for (y, src), v in pool_.items():
        n = PER_YEAR // (2 if 2012 <= y <= last else 1)
        if len(v) < n:
            print("few games", y, src, len(v))
        for g, b in v[:: max(1, len(v) // n)][:n]:
            need[(src, b)].add(g); inref.add(g)
    path = {(s, int(f.name[6:11])): f for s in files for f in files[s]}
    count = [Counter() for _ in range(HI - LO + 1)]
    with Pool(6 if more else 4) as p:
        for res in p.imap_unordered(ref, [(path[k], v) for k, v in need.items()], chunksize=16):
            for _, hs in res:
                for k, x in enumerate(hs):
                    count[k][x] += 1
    known = [{x: c for x, c in Counter.items(z) if c >= KNOWN} for z in count]
    print(len(inref), "reference games,", sum(map(len, known)), f"known positions, {time.time() - t0:.0f}s", flush=True)
    jobs = []
    for s in files:
        o = O / "theory" / s / "moves"; o.mkdir(parents=True, exist_ok=True); jobs += [(f, o / f.name) for f in files[s]]
    with Pool(6 if more else 4, init, (known, inref)) as p:
        for _ in p.imap_unordered(theory, jobs, chunksize=16):
            pass
    print(f"END {len(jobs)} batches, {time.time() - t0:.0f}s")
