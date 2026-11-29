import sys, os, json, glob
from urllib.parse import unquote
acc, key, label = sys.argv[1], sys.argv[2], sys.argv[3]
# Project root = two folders up from this script (analysis/browser/ -> zebrafish_rotation/)
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
D = glob.glob(f"{ROOT}/{acc}/ncbi_dataset/data/{acc}")[0]
OUT = f"{ROOT}/analysis/browser/data/{key}"
os.makedirs(OUT, exist_ok=True)
SHARD = 500
# chromosomes
chroms = []; cidx = {}
for line in open(f"{D}/sequence_report.jsonl"):
    r = json.loads(line)
    t = r.get("assignedMoleculeLocationType")
    if t == "Chromosome": nm = "chr" + r["chrName"]
    elif t == "Mitochondrion": nm = "chrMT"
    else: nm = r["refseqAccession"]
    cidx[r["refseqAccession"]] = len(chroms)
    chroms.append([nm, r["length"], r["refseqAccession"], r.get("role", "")])
NOTNC = {"protein_coding", "V_segment", "C_region", "D_segment", "J_segment"}
RNA = {"lnc_RNA","tRNA","rRNA","snRNA","snoRNA","miRNA","ncRNA","antisense_RNA","RNase_P_RNA","transcript","primary_transcript","scRNA","SRP_RNA","Y_RNA","RNase_MRP_RNA","telomerase_RNA","vault_RNA"}
def attrs(s):
    d = {}
    for kv in s.rstrip("\n").split(";"):
        i = kv.find("=")
        if i > 0: d[kv[:i]] = kv[i+1:]
    return d
genes = []        # dicts
gid_idx = {}      # GFF ID -> index in genes
rna_gene = {}     # rna ID -> (gene index, rna dict)
bts = []; btidx = {}
n = 0
for line in open(f"{D}/genomic.gff"):
    if line[0] == "#": continue
    p = line.split("\t")
    if len(p) < 9: continue
    ty = p[2]
    if ty == "gene" or ty == "pseudogene":
        a = attrs(p[8]); bt = a.get("gene_biotype", ty)
        if p[0] not in cidx: continue
        if bt not in btidx: btidx[bt] = len(bts); bts.append(bt)
        db = unquote(a.get("Dbxref", ""))
        gid = 0; zfin = ""
        for x in db.split(","):
            if x.startswith("GeneID:"): gid = int(x[7:])
            elif x.startswith("ZFIN:"): zfin = x[5:]
        g = dict(chr=cidx[p[0]], s=int(p[3]), e=int(p[4]), st=1 if p[6] == "+" else 0, bt=btidx[bt],
                 id=gid, name=unquote(a.get("Name", a.get("gene", ""))), desc=unquote(a.get("description", "")),
                 zfin=zfin, syn=unquote(a.get("gene_synonym", "")), nc=(ty == "gene" and bt not in NOTNC), rnas=[], seqid=p[0], gffid=a.get("ID", ""))
        gid_idx[g["gffid"]] = len(genes); genes.append(g)
    elif ty in RNA:
        a = attrs(p[8]); par = a.get("Parent")
        if par in gid_idx and genes[gid_idx[par]]["nc"]:
            r = dict(type=ty, tid=unquote(a.get("transcript_id", a.get("ID", "").replace("rna-", ""))), exons=[], name=unquote(a.get("product", "")))
            genes[gid_idx[par]]["rnas"].append(r); rna_gene[a.get("ID")] = r
    elif ty == "exon":
        i = p[8].find("Parent=")
        if i >= 0:
            par = p[8][i+7:].split(";")[0].rstrip("\n")
            r = rna_gene.get(par)
            if r is not None: r["exons"].append((int(p[3]), int(p[4])))
print("genes", len(genes), "nc", sum(g["nc"] for g in genes), flush=True)
genes.sort(key=lambda g: (g["chr"], g["s"], g["e"]))
ncl = [g for g in genes if g["nc"]]
for i, g in enumerate(ncl): g["ncIdx"] = i
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(comp)[::-1]
need = {}
for g in ncl: need.setdefault(g["seqid"], []).append(g)
shards = {}
def put(g, item):
    sh = g["ncIdx"] // SHARD
    shards.setdefault(sh, {})[g["ncIdx"]] = item
def process(seqid, seq):
    for g in need.get(seqid, []):
        ts = []
        for r in g["rnas"]:
            ex = sorted(set(r["exons"]))
            if not ex: continue
            s = "".join(seq[a-1:b] for a, b in ex).upper()
            if g["st"] == 0: s = rc(s)
            ts.append([r["tid"], len(s), ",".join(f"{a}-{b}" for a, b in ex), s, r["type"], r["name"]])
        ts.sort(key=lambda t: -t[1]); ts = ts[:4]
        item = {"t": ts}
        span = g["e"] - g["s"] + 1
        multi = any(t[2].count(",") > 0 for t in ts)
        if (multi or not ts) and span <= 6000:
            s = seq[g["s"]-1:g["e"]].upper()
            item["g"] = s if g["st"] else rc(s)
        put(g, item)
cur = None; buf = []
for line in open(glob.glob(f"{D}/*_genomic.fna")[0]):
    if line[0] == ">":
        if cur in need: process(cur, "".join(buf))
        cur = line[1:].split()[0]; buf = []
    elif cur in need: buf.append(line.strip())
if cur in need: process(cur, "".join(buf))
nsh = (len(ncl) + SHARD - 1) // SHARD
tot = 0
for sh in range(nsh):
    items = [shards.get(sh, {}).get(i, {"t": []}) for i in range(sh*SHARD, min(len(ncl), (sh+1)*SHARD))]
    s = json.dumps(items, separators=(",", ":")); tot += len(s)
    open(f"{OUT}/seq_{sh}.json", "w").write(s)
cols = ["chr","start","end","strand","biotype","geneId","name","description","zfin","synonyms","ncIdx"]
rows = [[g["chr"], g["s"], g["e"], g["st"], g["bt"], g["id"], g["name"], g["desc"], g["zfin"], g["syn"], g.get("ncIdx", -1)] for g in genes]
meta = {"key": key, "acc": acc, "label": label, "chroms": chroms, "biotypes": bts, "cols": cols, "shard": SHARD, "nShards": nsh, "nNc": len(ncl), "genes": rows}
s = json.dumps(meta, separators=(",", ":")); open(f"{OUT}/genes.json", "w").write(s)
print("wrote", key, "genes.json", len(s)//1024, "KB; seq shards", nsh, "total", tot//1024, "KB", flush=True)
