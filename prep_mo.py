#!/usr/bin/env python3
"""Morpholino steric-block tiles: all 25-mer windows (sense) of each nc gene's first transcript (len 25..1000).
stage enum: unique 25-mers + per-gene tile index + own-isoform occurrence counts.  stage asm: write mo_<k>.json
Each gene -> string, one char per window: digit = other transcripts in RefSeq transcriptome with the same 25-mer (cap 9), '.' = has non-ACGT."""
import json, sys, os, array
stage, key = sys.argv[1], sys.argv[2]
D = f'analysis/browser/data/{key}'; OUT = f'analysis/browser/mo/{key}'; os.makedirs(OUT, exist_ok=True)
K = 25; MAXL = 1000
meta = json.load(open(f'{D}/genes.json')); sh = meta['shard']
ACC = set(l.strip() for l in open(f'analysis/browser/mo_acc_{key}.txt'))
def tiles(item):
    t = item.get('t') or []
    s = t[0][3] if t else item.get('g')
    if not s: return None
    if len(s) < K or len(s) > MAXL: return None
    return s, [x[3] for x in t if x[0] in ACC]
if stage == 'enum':
    idx = {}; per = []; own = []; tot = 0
    for k in range(meta['nShards']):
        for item in json.load(open(f'{D}/seq_{k}.json')):
            r = tiles(item)
            if not r: per.append(None); own.append(None); continue
            s, iso = r; ids = []; ow = []
            for i in range(len(s) - K + 1):
                w = s[i:i+K]
                if set(w) - set('ACGT'): ids.append(-1); ow.append(0); continue
                j = idx.get(w)
                if j is None: j = idx[w] = len(idx)
                ids.append(j); ow.append(sum(x.count(w) for x in iso))
            per.append(ids); own.append(ow); tot += len(ids)
    with open(f'{OUT}/tiles.txt', 'w') as f:
        for w in idx: f.write(w + '\n')
    json.dump([per, own], open(f'{OUT}/per.json', 'w'), separators=(',', ':'))
    print(key, 'windows', tot, 'unique', len(idx))
else:
    cnt = array.array('I')
    for l in open(f'{OUT}/counts.txt'):
        if l.strip(): cnt.append(int(l))
    per, own = json.load(open(f'{OUT}/per.json')); size = 0
    for k in range(meta['nShards']):
        out = []
        for ids, ow in zip(per[k*sh:(k+1)*sh], own[k*sh:(k+1)*sh]):
            if ids is None: out.append(''); continue
            out.append(''.join('.' if j < 0 else str(min(9, max(0, cnt[j] - o))) for j, o in zip(ids, ow)))
        json.dump(out, open(f'{D}/mo_{k}.json', 'w'), separators=(',', ':')); size += os.path.getsize(f'{D}/mo_{k}.json')
    print(key, 'mo bytes', size)
