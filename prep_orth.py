#!/usr/bin/env python3
"""Sequence-based human match for each zebrafish nc gene (snRNA, snoRNA, Other, miRNA).
Local (Smith-Waterman) alignment, +2/-3, gap -4. Significance: score above the max of a shuffle null.
Human refs: analysis/human/human_panel.fa, miRBase hairpin.fa (hsa-), and optional analysis/human/human_extra.fa
(NCBI RefSeq style headers; symbol is read from the parentheses).  usage: prep_orth.py <key>"""
import json, sys, re, random, collections
key = sys.argv[1]; D = f'analysis/browser/data/{key}'
random.seed(7)
def fasta(path):
    out = []; h = None; sq = []
    for l in open(path):
        l = l.strip()
        if l.startswith('>'):
            if h: out.append((h, ''.join(sq)))
            h = l[1:]; sq = []
        elif h: sq.append(l)
    if h: out.append((h, ''.join(sq)))
    return out
def norm(s): return s.upper().replace('U', 'T')
refs = []   # (symbol, acc, kind, seq)
for h, s in fasta('analysis/human/human_panel.fa'):
    sym, acc = h.split()[0].split('_NR_')[0], 'NR_' + h.split()[0].split('_NR_')[1]
    if sym == 'MIR17HG' or 'microRNA' in h or len(s) > 1000: continue
    refs.append((sym, acc, 'gene', norm(s)))
try:
    for h, s in fasta('analysis/human/human_extra.fa'):
        m = re.search(r'\(([A-Za-z0-9\-\.]+)\)', h)
        if m and h.startswith('NR_') and len(s) < 1000: refs.append((m.group(1), h.split()[0], 'gene', norm(s)))
except FileNotFoundError: pass
hp = [(h.split()[0], h.split()[1], norm(s)) for h, s in fasta('analysis/human/hairpin.fa') if h.startswith('hsa-')]
print(key, 'gene refs', len(refs), [r[0] for r in refs], 'human hairpins', len(hp))
def sw(a, b):
    m, n = len(a), len(b); ps = [0]*(n+1); pm = [0]*(n+1); pl = [0]*(n+1); best = (0, 0, 0)
    for i in range(1, m+1):
        cs = [0]*(n+1); cm = [0]*(n+1); cl = [0]*(n+1); ai = a[i-1]
        for j in range(1, n+1):
            if ai == b[j-1]: d = ps[j-1]+2; dm = 1
            else: d = ps[j-1]-3; dm = 0
            u = ps[j]-4; l = cs[j-1]-4
            if d >= u and d >= l: s = d; mm = pm[j-1]+dm; ll = pl[j-1]+1
            elif u >= l: s = u; mm = pm[j]; ll = pl[j]+1
            else: s = l; mm = cm[j-1]; ll = cl[j-1]+1
            if s <= 0: continue
            cs[j] = s; cm[j] = mm; cl[j] = ll
            if s > best[0]: best = (s, mm, ll)
        ps, pm, pl = cs, cm, cl
    return best
def kmers(s, k=6): return {s[i:i+k] for i in range(len(s)-k+1)}
hpk = [kmers(s) for _, _, s in hp]
def shuffle(s):
    l = list(s); random.shuffle(l); return ''.join(l)
meta = json.load(open(f'{D}/genes.json')); bts = meta['biotypes']
cands = []   # (ncIdx, group, seq)
shard = meta['shard']
rows = [r for r in meta['genes'] if r[10] >= 0]
elig = {'snRNA', 'snoRNA', 'miRNA'}
def grp(b): return b if b in elig else ('Other' if b not in ('tRNA', 'lncRNA', 'rRNA') else None)
want = {}
for r in rows:
    g = grp(bts[r[4]])
    if g: want[r[10]] = g
for k in range(meta['nShards']):
    arr = json.load(open(f'{D}/seq_{k}.json'))
    for i, it in enumerate(arr):
        n = k*shard + i
        if n in want:
            s = it['t'][0][3] if it.get('t') else it.get('g')
            if s and len(s) >= 40 and len(s) <= 400: cands.append((n, want[n], s))
print('candidates', len(cands), collections.Counter(c[1] for c in cands))
# null thresholds
thr = {}
pool = [c[2] for c in cands if c[1] != 'miRNA']
for sym, acc, kind, rs in refs:
    sc = [sw(shuffle(random.choice(pool)), rs)[0] for _ in range(120)]
    thr[sym + acc] = max(sc)
mir = [c[2] for c in cands if c[1] == 'miRNA']
msc = [sw(shuffle(random.choice(mir)), norm(random.choice(hp)[2]))[0] for _ in range(300)] if mir else [0]
mthr = max(msc); print('miRNA null max', mthr, 'gene null', sorted(set(thr.values()))[:5])
out = {}
for n, g, s in cands:
    res = []
    if g == 'miRNA':
        zk = kmers(s)
        top = sorted(range(len(hp)), key=lambda i: -len(zk & hpk[i]))[:8]
        for i in top:
            sc, mm, ll = sw(s, hp[i][2])
            if ll: res.append((sc, mm / ll * 100, ll / len(hp[i][2]) * 100, hp[i][0], hp[i][1], 'miRNA', mthr, ll))
    else:
        for sym, acc, kind, rs in refs:
            sc, mm, ll = sw(s, rs)
            if ll: res.append((sc, mm / ll * 100, ll / len(rs) * 100, sym, acc, 'gene', thr[sym + acc], ll))
    if not res: continue
    res.sort(reverse=True); b = res[0]; r2 = res[1] if len(res) > 1 else None
    out[n] = [b[3], b[4], round(b[1], 1), round(b[2], 1), b[0], 1 if (b[0] > b[6] and b[2] >= 50 and b[7] >= 30) else 0, b[5],
              (r2[3] if r2 else ''), (round(r2[1], 1) if r2 else 0), (round(r2[2], 1) if r2 else 0)]
sig = sum(1 for v in out.values() if v[5])
json.dump({'refs': sorted({r[0] for r in refs}), 'nHairpin': len(hp), 'res': out}, open(f'{D}/orth.json', 'w'), separators=(',', ':'))
print(key, 'evaluated', len(out), 'significant', sig)
