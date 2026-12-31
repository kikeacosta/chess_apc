"""Evaluate the panel games with Stockfish on a small fixed budget, last position first.

Usage:  python py/mq_panel_eval.py ROOT [NODES=1000] [--workers 6] [--first N] [--max-hours H]
Input   ROOT/data/move_quality_panel/moves/batch_NNNNN.csv.gz   (py/mq_panel_games.py), 200 games each,
        in the frozen order
Output  ROOT/data/move_quality_panel/evals_<NODES>_back/batch_NNNNN.csv.gz   one row per game:
        game_id, first_ply, evals, best   (both lists run forward, one entry per position)
          evals  centipawns for White; "#3" / "#-3" = mate for White / Black; the result if the game is over
          best   the engine's move, "=" when it is the move played, "-" if the game is over

Each game starts from an empty hash table and is searched from its last position back to the first. The
engine then already knows what followed a move when it judges the position before it, so a game evaluated
at 1,000 nodes says about 90% of what it says at 25,000 (docs/S4_move_quality.html, appendix). One single-threaded
engine per worker and fixed nodes: results do not depend on the machine or its load.

Finished batches are skipped, so the run can be stopped at any time and restarted with the same command.
To stop cleanly, create a file named STOP in the output folder: each worker finishes its batch first. The
file is removed at the next start.
"""
import argparse, csv, gzip, io, os, subprocess, time
from multiprocessing import Pool
from pathlib import Path

SIZE = 200                      # games per batch, as written by py/mq_panel_games.py
FIRST_PLY, LAST_PLY = 18, 200   # half-moves already played before the position


class Engine:
    """Stockfish over a plain pipe. python-chess would parse every info line, which costs as much as a
    search this short."""
    def __init__(self, exe, nodes):
        self.p = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, bufsize=0,
                                  creationflags=getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0))
        self.out, self.nodes = io.BufferedReader(self.p.stdout, 1 << 16), nodes
        self.send("uci\nsetoption name Threads value 1\nsetoption name Hash value 4\n"); self.ready()

    def send(self, text):
        self.p.stdin.write(text.encode())

    def line(self):
        x = self.out.readline()
        if not x:
            raise RuntimeError("the engine stopped")
        return x

    def ready(self):
        self.send("isready\n")
        while self.line().strip() != b"readyok":
            pass

    def search(self, moves):
        """(score for the side to move as [b"cp" or b"mate", value], best move)"""
        self.send(f"position startpos moves {moves}\ngo nodes {self.nodes}\n")
        info = None
        while True:
            x = self.line()
            if x.startswith(b"bestmove"):
                return info.split(b" score ", 1)[1].split(None, 2)[:2], x.split()[1].decode()
            if b" score " in x:
                info = x

    def game(self, moves, over):
        """Evaluations and engine moves of one game, in the order played."""
        self.send("ucinewgame\n"); self.ready()
        evals, best = [], []
        for ply in range(min(len(moves), LAST_PLY), FIRST_PLY - 1, -1):
            if ply == len(moves) and over:
                evals.append(over); best.append("-"); continue
            (kind, v), b = self.search(" ".join(moves[:ply]))
            v = int(v) if ply % 2 == 0 else -int(v)
            evals.append(str(v) if kind == b"cp" else f"#{v}")
            best.append("=" if ply < len(moves) and b == moves[ply] else b)
        return " ".join(reversed(evals)), " ".join(reversed(best)), len(evals)


def init(exe, nodes):
    global ENG, START
    START = (exe, nodes); ENG = Engine(*START)


def batch(job):
    global ENG
    src, dst, stop_at = job
    if time.time() > stop_at or (dst.parent / "STOP").exists():
        return 0, 0, []
    buf, games, pos, failed = io.StringIO(newline=""), 0, 0, []
    w = csv.writer(buf, lineterminator="\n"); w.writerow(["game_id", "first_ply", "evals", "best"])
    with gzip.open(src, "rt", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            try:
                evals, best, n = ENG.game(r["moves"].split(), r["over"])
            except (RuntimeError, OSError):   # the engine quit on this game: leave it out, go on with a new one
                failed.append(r["game_id"]); ENG.p.kill(); ENG = Engine(*START); continue
            w.writerow([r["game_id"], FIRST_PLY, evals, best]); games += 1; pos += n
    tmp = dst.with_suffix(".tmp")
    tmp.write_bytes(gzip.compress(buf.getvalue().encode())); os.replace(tmp, dst)
    return games, pos, failed


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path); ap.add_argument("nodes", type=int, nargs="?", default=1000)
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--first", type=int, default=10**9)
    ap.add_argument("--max-hours", type=float, default=1e6)
    ap.add_argument("--folder", default="move_quality_panel")   # move_quality_lumbra for the games before TWIC
    a = ap.parse_args(); d = a.root / "data" / a.folder
    out = d / f"evals_{a.nodes}_back"; out.mkdir(exist_ok=True); (out / "STOP").unlink(missing_ok=True)
    src = [f for f in sorted((d / "moves").glob("batch_*.csv.gz")) if (int(f.name[6:11]) - 1) * SIZE < a.first]
    todo = [f for f in src if not (out / f.name).exists()]
    print(f"{len(todo)} of {len(src)} batches to evaluate, about {SIZE} games each", flush=True)
    exe = next((a.root / "raw/tools/stockfish19").rglob("*.exe"))
    t0 = last = time.time(); done = games = pos = 0; lost = []
    with Pool(a.workers, init, (str(exe), a.nodes)) as p:
        for g, n, failed in p.imap_unordered(batch, [(f, out / f.name, t0 + a.max_hours * 3600) for f in todo]):
            done += g > 0; games += g; pos += n; lost += failed
            if failed:
                print("the engine quit on games", *failed, flush=True)
            if len(lost) > 100:
                raise SystemExit("the engine quit on more than 100 games: check it before going on")
            if g and (time.time() - last > 300 or len(todo) <= 40):
                last = time.time(); s = last - t0
                print(f"{done}/{len(todo)} batches, {games} games, {s / 3600:.2f} h, {games / s:.1f} games/s, "
                      f"about {(len(todo) - done) * s / done / 3600:.1f} h left", flush=True)
        s = time.time() - t0
        print(f"END {done}/{len(todo)} batches, {games} games, {pos} positions, {s / 60:.1f} min, "
              f"{games / s:.1f} games/s, {pos / s:.0f} positions/s, {len(lost)} games left out", flush=True)
