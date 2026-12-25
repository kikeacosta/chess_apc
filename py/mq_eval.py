"""Evaluate every position of a list of TWIC games with Stockfish at fixed nodes.

Usage:  python py/mq_eval.py ROOT NODES [--workers 7] [--games N] [--max-seconds S]
Input   ROOT/data/move_quality_pilot/sample.csv   (issue, white, black, round, event, ... from
                                                   R/mq_pilot_sample.R; evaluated in file order)
        ROOT/raw/twic/twicNNNNg.zip
Output  ROOT/data/move_quality_pilot/evals_<NODES>/<game_id>.csv   one row per position

One single-threaded engine per worker, fixed nodes and a cleared hash per game, so results do not
depend on the machine, its load or its power state. Finished games are skipped: the run can be
stopped and restarted. Positions run from before move 10 to after move 100.
"""
import argparse, csv, ctypes, io, os, re, sys, time, zipfile
from multiprocessing import Pool
from pathlib import Path
import chess, chess.engine, chess.pgn

FIRST_PLY, LAST_PLY = 18, 200   # plies already played before the position


def norm(s):
    return re.sub(r"\s+", " ", s or "").strip()


def load_games(root, rows):
    """PGN movetext of the sampled games, from the TWIC zips."""
    want = {}
    for r in rows:
        want.setdefault(int(r["issue"]), []).append(r)
    found = {}
    for issue, rs in want.items():
        z = zipfile.ZipFile(root / f"raw/twic/twic{issue}g.zip")
        name = next(n for n in z.namelist() if n.lower().endswith(".pgn"))
        txt = z.read(name).decode("utf-8", errors="replace").replace("\r\n", "\n")
        keys = {(norm(r["white"]), norm(r["black"]), norm(r["round"]), norm(r["event"])): r["game_id"] for r in rs}
        for chunk in re.split(r"(?=^\[Event )", txt, flags=re.M):
            t = dict(re.findall(r'^\[(\w+) "(.*)"\]\s*$', chunk, flags=re.M))
            k = tuple(norm(t.get(x)) for x in ("White", "Black", "Round", "Event"))
            if k in keys:
                found[keys[k]] = chunk
    return found


def cpu_seconds(pid):
    """CPU time used by a process (Windows): speed per CPU second does not depend on other jobs."""
    k = ctypes.windll.kernel32
    k.OpenProcess.restype = ctypes.c_void_p
    h = ctypes.c_void_p(k.OpenProcess(0x1000, False, pid))
    t = [ctypes.c_ulonglong() for _ in range(4)]
    k.GetProcessTimes(h, *map(ctypes.byref, t)); k.CloseHandle(h)
    return (t[2].value + t[3].value) / 1e7


def init(engine_path, nodes, out):
    global ENG, NODES, OUT
    ENG = chess.engine.SimpleEngine.popen_uci(engine_path, timeout=300,
                                              creationflags=0x00004000)  # below-normal priority
    ENG.configure({"Threads": 1, "Hash": 32, "UCI_ShowWDL": True})
    NODES, OUT = nodes, Path(out)


def positions(gid, board, moves):
    """Evaluate one game. Returns its rows and the nodes searched."""
    rows, nodes = [], 0
    for ply in range(len(moves) + 1):
        if FIRST_PLY <= ply <= LAST_PLY:
            r = {"game_id": gid, "ply": ply, "played": moves[ply].uci() if ply < len(moves) else ""}
            if board.is_game_over():
                r |= {"cp": "", "mate": "", "best": "", "depth": "", "nodes": 0,
                      "over": board.result(), "exp": ""}
            else:
                info = ENG.analyse(board, chess.engine.Limit(nodes=NODES), game=gid)
                sc = info["score"].white()
                r |= {"cp": "" if sc.is_mate() else sc.score(), "mate": sc.mate() if sc.is_mate() else "",
                      "best": info["pv"][0].uci() if info.get("pv") else "", "depth": info["depth"],
                      "nodes": info["nodes"], "over": "",
                      "exp": round(info["wdl"].white().expectation(), 4) if "wdl" in info else ""}
                nodes += info["nodes"]
            rows.append(r)
        if ply < len(moves):
            board.push(moves[ply])
    return rows, nodes


def engine_pid():
    return ENG.transport.get_pid()


def run(job):
    gid, pgn, max_seconds = job
    global START
    START = globals().get("START") or time.time()     # after the engine has loaded
    if time.time() - START > max_seconds:
        return gid, 0, 0, 0.0, os.getpid(), engine_pid()
    cpu0 = cpu_seconds(engine_pid())
    game = chess.pgn.read_game(io.StringIO(pgn))
    rows, nodes = positions(gid, game.board(), list(game.mainline_moves()))
    if rows:
        tmp = OUT / f"{gid}.tmp"
        with open(tmp, "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
        os.replace(tmp, OUT / f"{gid}.csv")
    return gid, len(rows), nodes, cpu_seconds(engine_pid()) - cpu0, os.getpid(), engine_pid()


def end_run(pids):
    """Pool shutdown hangs on Windows while the engine threads are alive. Every result is on disk
    by now, so end the workers and engines this run started, then this process."""
    for i in pids:
        try:
            os.kill(i, 9)
        except OSError:
            pass
    os._exit(0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path); ap.add_argument("nodes", type=int)
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--games", type=int, default=None)
    ap.add_argument("--max-seconds", type=float, default=float("inf"))
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    pilot = a.root / "data/move_quality_pilot"
    out = pilot / f"evals_{a.nodes}{a.tag}"; out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(pilot / "sample.csv", encoding="utf-8")))[: a.games]
    pgns = load_games(a.root, rows)
    missing = [r["game_id"] for r in rows if r["game_id"] not in pgns]
    print(f"{len(rows)} games in the sample, {len(missing)} not found in the zips {missing[:5]}", flush=True)
    todo = [r["game_id"] for r in rows if r["game_id"] in pgns and not (out / f"{r['game_id']}.csv").exists()]
    exe = next((a.root / "raw/tools/stockfish19").rglob("*.exe"))
    t0 = time.time(); done = pos = nodes = cpu = 0
    p = Pool(a.workers, init, (str(exe), a.nodes, str(out)))
    pids = set()
    for gid, n, k, c, *pid in p.imap_unordered(run, [(g, pgns[g], a.max_seconds) for g in todo]):
        pids.update(pid)
        if n:
            done += 1; pos += n; nodes += k; cpu += c
            if done % 10 == 0 or done == len(todo):
                e = time.time() - t0
                print(f"{done}/{len(todo)} games, {pos} positions, {e:.0f}s, {pos / e:.1f} pos/s, "
                      f"{nodes / max(cpu, 1e-9) / 1e6:.3f} Mnodes per CPU second", flush=True)
    e = time.time() - t0
    print(f"END {done} games, {pos} positions, {nodes / 1e6:.0f}M nodes, {e:.0f}s, {pos / e:.1f} pos/s, "
          f"{nodes / max(cpu, 1e-9) / 1e6:.3f} Mnodes per CPU second", flush=True)
    end_run(pids)
