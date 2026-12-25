"""Evaluate the panel games with Stockfish at fixed nodes, saving 25 games per file.

Usage:  python py/mq_panel_eval.py ROOT NODES [--workers 6] [--first N] [--max-hours H] [--check] [--size 25]
Input   ROOT/data/move_quality_panel/games.csv.gz   (py/mq_panel_games.py), evaluated in file order
Output  ROOT/data/move_quality_panel/evals_<NODES>/batch_NNNNN.csv.gz   one row per position, columns
        as in py/mq_eval.py

--first N   only the first N games of the order; --check = the 500 check games (the first 500)
--size N    games per file. Use 5 for slow runs (1M nodes), and never change it within a folder
Finished batches are skipped, so the run can be stopped at any time and restarted with the same
command; at most the batches in progress are lost. To stop cleanly, create a file named STOP in
the output folder: each worker finishes its batch first. The file is removed at the next start.
"""
import argparse, csv, gzip, io, os, time
from multiprocessing import Pool
from pathlib import Path
import chess
import mq_eval as e



def batch(job):
    out, b, games, stop_at = Path(job[0]), *job[1:]
    if time.time() > stop_at or (out / "STOP").exists():
        return b, 0, 0, 0, 0.0, os.getpid(), e.engine_pid()
    cpu0, rows, nodes = e.cpu_seconds(e.engine_pid()), [], 0
    for gid, moves in games:
        r, n = e.positions(gid, chess.Board(), [chess.Move.from_uci(m) for m in moves.split()])
        rows += r; nodes += n
    buf = io.StringIO(newline=""); w = csv.DictWriter(buf, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
    tmp = out / f"batch_{b:05d}.tmp"
    tmp.write_bytes(gzip.compress(buf.getvalue().encode())); os.replace(tmp, out / f"batch_{b:05d}.csv.gz")
    return b, len(games), len(rows), nodes, e.cpu_seconds(e.engine_pid()) - cpu0, os.getpid(), e.engine_pid()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path); ap.add_argument("nodes", type=int)
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--first", type=int, default=10**9)
    ap.add_argument("--max-hours", type=float, default=1e6); ap.add_argument("--check", action="store_true")
    ap.add_argument("--size", type=int, default=25)
    a = ap.parse_args(); d = a.root / "data/move_quality_panel"
    out = d / f"evals_{a.nodes}"; out.mkdir(exist_ok=True); (out / "STOP").unlink(missing_ok=True)
    todo = {}
    for r in csv.DictReader(gzip.open(d / "games.csv.gz", "rt", encoding="utf-8", newline="")):
        o = int(r["order"])                       # batches follow the frozen order, whatever was dropped
        if o <= (500 if a.check else a.first):
            todo.setdefault((o - 1) // a.size + 1, []).append((r["game_id"], r["moves"]))
    todo = {b: g for b, g in todo.items() if not (out / f"batch_{b:05d}.csv.gz").exists()}
    total = sum(map(len, todo.values())); print(f"{total} games to evaluate in {len(todo)} batches", flush=True)
    exe = next((a.root / "raw/tools/stockfish19").rglob("*.exe"))
    p = Pool(a.workers, e.init, (str(exe), a.nodes, str(out))); t0 = last = time.time()
    games = pos = nodes = cpu = 0; pids = set()
    for b, g, k, n, c, *pid in p.imap_unordered(batch, [(str(out), b, g, t0 + a.max_hours * 3600) for b, g in sorted(todo.items())]):
        pids.update(pid); games += g; pos += k; nodes += n; cpu += c
        if g and (time.time() - last > 600 or len(todo) <= 40):
            last = time.time(); s = last - t0
            print(f"{games}/{total} games, {pos} positions, {s / 3600:.2f} h, {s / games:.2f} s per game, "
                  f"about {(total - games) * s / games / 3600:.1f} h left", flush=True)
    s = time.time() - t0
    print(f"END {games}/{total} games, {pos} positions, {nodes / 1e6:.0f}M nodes, {s / 60:.1f} min, "
          f"{s / max(games, 1):.2f} s per game, {nodes / max(cpu, 1e-9) / 1e6:.3f} Mnodes per CPU second", flush=True)
    e.end_run(pids)
