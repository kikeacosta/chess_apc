"""Move-quality panel: the 100 largest single-game losses, for a look by hand.

Usage: python py/mq_panel_outliers.py [root=.]
Reads  data/move_quality_panel/loss_1000_back.csv.gz, moves/, evals_1000_back/, sample and extension
Writes intermediate/mq_outliers.csv

A wrong or missing move in the source leaves a trace: a piece is left hanging and neither player seems to notice,
so both sides lose a lot on one move after another. `run` is the longest such series (0.15 or more per move).
`against` = 1 when the last position is clearly won (0.95 or more) for the side that lost the game.
"""
import csv, gzip, glob, heapq, math, os, sys
root = sys.argv[1] if len(sys.argv) > 1 else '.'
D = os.path.join(root, 'data/move_quality_panel')
rd = lambda p: csv.DictReader(gzip.open(p, 'rt', encoding='utf-8', newline=''))
top, loss = [], []
for r in rd(f'{D}/loss_1000_back.csv.gz'):
    if r['opp_loss'] and int(r['moves']) >= 10:
        x = (float(r['loss']), r['game_id'], r['white'])
        if len(top) < 100: heapq.heappush(top, (x, r['order']) + (tuple(r.items()),))
        elif x > top[0][0]: heapq.heapreplace(top, (x, r['order'], tuple(r.items())))
top.sort(reverse=True)
want = {t[0][1] for t in top}
info = {}
for f in ('sample', 'extension'):
    for r in rd(f'{D}/{f}.csv.gz'):
        if r['game_id'] in want: info[r['game_id']] = r
ev, mv = {}, {}
for p in glob.glob(f'{D}/moves/batch_*.csv.gz'):
    with gzip.open(p, 'rt', encoding='utf-8') as f: ids = f.read()
    hit = [r for r in csv.DictReader(ids.splitlines()) if r['game_id'] in want] if any(',' + g + ',' in ids for g in want) else []
    if hit:
        for r in hit: mv[r['game_id']] = r
        for r in rd(f'{D}/evals_1000_back/{os.path.basename(p)}'):
            if r['game_id'] in want: ev[r['game_id']] = r
def score(v):
    if v in ('1-0', '0-1', '1/2-1/2'): return {'1-0': 1, '0-1': 0}.get(v, 0.5)
    if v[0] == '#': return 0.0 if v[1] == '-' else 1.0
    return 1 / (1 + math.exp(-0.00368208 * float(v)))
out = []
for (l, g, w), _, row in top:
    row = dict(row); e = [score(v) for v in ev[g]['evals'].split()]; best = ev[g]['best'].split(); first = int(ev[g]['first_ply'])
    m = mv[g]['moves'].split(); run = cur = 0; worst = (0, 0)
    for i in range(len(e) - 1):
        d = (e[i] - e[i + 1]) * (1 if (first + i) % 2 == 0 else -1)
        cur = cur + 1 if d >= 0.15 else 0; run = max(run, cur)
        if d > worst[0]: worst = (d, first + i)
    res = info[g].get('result', '')
    last = e[-1]; against = int((res == '0-1' and last >= .95) or (res == '1-0' and last <= .05))
    out.append(dict(loss=l, game_id=g, side='white' if w in ('TRUE', 'True', '1') else 'black', year=row['year'], age=row['age'], elo=row['elo'], opp_elo=row['opp_elo'], moves=row['moves'],
                    opp_loss=row['opp_loss'], result=res, last=round(last, 2), against=against, run=run, n_ply=len(m)))
with open('intermediate/mq_outliers.csv', 'w', newline='\n', encoding='utf-8') as f:
    z = csv.DictWriter(f, out[0].keys(), lineterminator='\n'); z.writeheader(); z.writerows(out)
print(len(out), 'cases; loss', out[-1]['loss'], 'to', out[0]['loss'], '; run >= 3:', sum(o['run'] >= 3 for o in out), '; result against the last position:', sum(o['against'] for o in out))
