import json, collections, math
d = collections.defaultdict(list)
for l in open('overnight/mixed.jsonl'):
    r = json.loads(l); d[(r['D'], r['beta'])].append(r)
out = collections.defaultdict(list)
for k in sorted(d, key=lambda k: (k[0], -k[1])):
    rs = sorted(d[k], key=lambda r: r['eps'])
    won = [r['m2'] > 0.1 for r in rs]        # aligned state took over
    lo = max([r['eps'] for r, w in zip(rs, won) if w], default=None); hi = min([r['eps'] for r, w in zip(rs, won) if not w], default=None)
    flag = ""
    if lo is None: lo = 0.5; flag = "ordered never won (line below first point)"
    if hi is None: flag = "ordered always won"; print(k, flag); continue
    if lo > hi: flag += " non-monotonic"; lo, hi = min(lo, hi), max(lo, hi)
    aft = [r for r in rs if r['eps'] >= hi][0]
    c = (lo + hi)/2; e = (hi - lo)/2
    print("D=%d beta=%5.2f eps_c/pi=%.4f +- %.4f  s=%.3f +- %.3f  beyond: q2=%.2f ms2=%.3f  %s" % (k[0], k[1], c, e, (c - .5)*math.pi*abs(k[1]), e*math.pi*abs(k[1]), aft['q2'], aft['ms2'], flag))
    out[k[0]].append([k[1], c, e, aft['q2']])
json.dump(out, open('overnight/mixed_lines.json', 'w'))
