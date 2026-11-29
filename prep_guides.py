#!/usr/bin/env python3
"""Stage A: enumerate SpCas9 NGG guides per nc gene from the page's own sequences.
Reference sequence R per gene: genomic span 'g' if present, else the transcript if single-exon.
Order: R+ guides ascending, then R- guides (R reverse-complemented) ascending. JS must match.
usage: prep_guides.py enum <key> | asm <key>"""
import json, re, sys, os, array
key, stage = sys.argv[2], sys.argv[1]
D = f'analysis/browser/data/{key}'
OUT = f'analysis/browser/guides/{key}'
os.makedirs(OUT, exist_ok=True)
RC = str.maketrans('ACGT', 'TGCA')
PAT = re.compile(r'(?=([ACGT]{20})[ACGT]GG)')
def refseq(item):
    if item.get('g'): return item['g']
    t = item.get('t') or []
    if t and ',' not in t[0][2]: return t[0][3]
    return None
def guides(R):
    out = [m.group(1) for m in PAT.finditer(R)]
    rc = R.translate(RC)[::-1]
    out += [m.group(1) for m in PAT.finditer(rc)]
    return out
meta = json.load(open(f'{D}/genes.json'))
nsh = meta['nShards']
if stage == 'enum':
    idx = {}; per = []   # per[n] = list of unique idx
    lens = 0
    for k in range(nsh):
        for item in json.load(open(f'{D}/seq_{k}.json')):
            R = refseq(item); ids = []
            if R:
                for g in guides(R):
                    j = idx.get(g)
                    if j is None: j = idx[g] = len(idx)
                    ids.append(j)
            per.append(ids); lens += len(ids)
    with open(f'{OUT}/guides.txt', 'w') as f:
        for g in idx: f.write(g + '\n')
    json.dump(per, open(f'{OUT}/per.json', 'w'), separators=(',', ':'))
    print(key, 'genes', len(per), 'guide instances', lens, 'unique', len(idx))
else:
    cnt = open(f'{OUT}/counts.tsv').read().split('\n')
    ex = array.array('I'); sd = array.array('I')
    for line in cnt:
        if line:
            a, b = line.split('\t'); ex.append(int(a)); sd.append(int(b))
    per = json.load(open(f'{OUT}/per.json'))
    per_sh = meta['shard']
    tot = 0
    for k in range(nsh):
        sh = []
        for ids in per[k * per_sh:(k + 1) * per_sh]:
            sh.append([min(ex[j], 255) * 4096 + min(sd[j], 4095) for j in ids])
        json.dump(sh, open(f'{D}/gd_{k}.json', 'w'), separators=(',', ':'))
        tot += os.path.getsize(f'{D}/gd_{k}.json')
    print(key, 'gd bytes', tot)
