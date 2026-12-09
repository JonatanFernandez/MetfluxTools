"""quant.sf (8 GEO samples) -> per-gene TPM tables, keyed by FlyBase symbol."""
import gzip, json, os, re, sys, statistics

GTF   = sys.argv[1]      # Ensembl GTF .gz
QUANT = sys.argv[2]      # dir with GSM*.quant.sf.gz
MODEL = sys.argv[3]      # data/fruitfly-gem/model.json
TX2   = sys.argv[4]      # tx2gene.json (model-gene fallback)
OUT   = sys.argv[5]      # output dir

SAMPLES = [
    ("8024327", "ctrl.Suc.rep1",     "ctrl",     "Suc"),
    ("8024328", "ctrl.Suc.rep2",     "ctrl",     "Suc"),
    ("8024329", "ctrl.Pe.rep1",      "ctrl",     "Pe"),
    ("8024330", "ctrl.Pe.rep2",      "ctrl",     "Pe"),
    ("8024331", "aubRNAi.Suc.rep1",  "aubRNAi",  "Suc"),
    ("8024332", "aubRNAi.Suc.rep2",  "aubRNAi",  "Suc"),
    ("8024333", "aubRNAi.Pe.rep1",   "aubRNAi",  "Pe"),
    ("8024334", "aubRNAi.Pe.rep2",   "aubRNAi",  "Pe"),
]

# ---- FBtr -> symbol -------------------------------------------------------
tx2sym, tx2fb = {}, {}
rx_g = re.compile(r'gene_id "([^"]+)"')
rx_t = re.compile(r'transcript_id "([^"]+)"')
rx_n = re.compile(r'gene_name "([^"]+)"')
with gzip.open(GTF, "rt", errors="replace") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] != "transcript":
            continue
        t = rx_t.search(f[8]); g = rx_g.search(f[8]); n = rx_n.search(f[8])
        if not t or not g:
            continue
        tx2fb[t.group(1)] = g.group(1)
        tx2sym[t.group(1)] = (n.group(1) if n else g.group(1))
print(f"GTF: {len(tx2sym)} transcripts", file=sys.stderr)

fallback = json.load(open(TX2))
fb2sym = fallback["fb2sym"]
for t, fb in fallback["tx2fb"].items():
    if t not in tx2sym and fb in fb2sym:
        tx2sym[t] = fb2sym[fb]
        tx2fb[t] = fb
print(f"+ fallback -> {len(tx2sym)}", file=sys.stderr)

# ---- read the 8 quant.sf --------------------------------------------------
tpm = {}            # symbol -> [8 values]
unmatched = {}
ntx = 0
for k, (gsm, label, _, _) in enumerate(SAMPLES):
    path = os.path.join(QUANT, f"GSM{gsm}.quant.sf.gz")
    with gzip.open(path, "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")
        iN, iT = head.index("Name"), head.index("TPM")
        for line in fh:
            c = line.rstrip("\n").split("\t")
            name, v = c[iN], float(c[iT])
            if k == 0:
                ntx += 1
            sym = tx2sym.get(name)
            if sym is None:
                if k == 0:
                    unmatched[name] = v
                continue
            row = tpm.get(sym)
            if row is None:
                row = tpm[sym] = [0.0] * 8
            row[k] += v
print(f"transcripts/sample {ntx}; unmatched in rep1 {len(unmatched)} "
      f"(TPM sum {sum(unmatched.values()):.1f}); genes {len(tpm)}", file=sys.stderr)
top = sorted(unmatched.items(), key=lambda kv: -kv[1])[:8]
print("  top unmatched:", ", ".join(f"{a}={b:.1f}" for a, b in top), file=sys.stderr)

# ---- model genes ----------------------------------------------------------
model = json.load(open(MODEL))
mgenes = [g[1] for g in model["genes"]]
upper = {s.upper(): s for s in tpm}
hit = {g: upper[g.upper()] for g in mgenes if g.upper() in upper}
print(f"model genes {len(mgenes)}; with TPM {len(hit)} "
      f"({100*len(hit)/len(mgenes):.1f} %)", file=sys.stderr)

os.makedirs(OUT, exist_ok=True)
cols = [s[1] for s in SAMPLES]

def write(path, rows, header):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for name, vals in rows:
            fh.write(name + "\t" + "\t".join(f"{v:.4f}" for v in vals) + "\n")
    print("wrote", path, len(rows), "rows", file=sys.stderr)

# genome-wide, per replicate
write(os.path.join(OUT, "isc_tpm_genomewide_8samples.tsv"),
      sorted(tpm.items()), ["gene"] + cols)

# model genes only, per replicate (for the app's cell-type builder & the 2x2 CLI)
write(os.path.join(OUT, "isc_tpm_model_8samples.tsv"),
      [(g, tpm[hit[g]]) for g in mgenes if g in hit], ["gene"] + cols)

# condition means, model genes (one column per cell of the 2x2)
CELLS = [("ctrl_Suc", [0, 1]), ("ctrl_Pe", [2, 3]),
         ("aubRNAi_Suc", [4, 5]), ("aubRNAi_Pe", [6, 7])]
write(os.path.join(OUT, "isc_tpm_model_4cells.tsv"),
      [(g, [statistics.mean(tpm[hit[g]][i] for i in idx) for _, idx in CELLS])
       for g in mgenes if g in hit],
      ["gene"] + [c for c, _ in CELLS])

json.dump({"samples": SAMPLES, "nTranscripts": ntx, "nGenes": len(tpm),
           "nModelGenes": len(mgenes), "nModelGenesWithTpm": len(hit),
           "nUnmatchedTx": len(unmatched),
           "unmatchedTpmSum": round(sum(unmatched.values()), 2)},
          open(os.path.join(OUT, "expr_stats.json"), "w"), indent=1)
