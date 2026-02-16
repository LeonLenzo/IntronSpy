#!/usr/bin/env python3
"""
Intron marker pipeline: gene extraction → BLAST → alignment scanning → primer design.
Each step is skipped if output already exists. Configure via params.txt.
"""

import csv, math, os, subprocess, tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

# ── Config ────────────────────────────────────────────────────────────────────

def load_params(path="params.txt"):
    p = {}
    with open(path) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if "=" in line:
                k, v = [x.strip() for x in line.split("=", 1)]
                p[k] = v
    return p

P         = load_params()
DIR1      = Path(P["GENOME_DIR_1"])
DIR2      = Path(P["GENOME_DIR_2"])
BLAST_DIR = Path(P["BLAST_DIR"])
RUNS_DIR  = Path(P["RUNS_DIR"])
WORKERS   = int(P["WORKERS"])
THREADS   = int(P["BLAST_THREADS"])
MIN_ID    = float(P["BLAST_MIN_IDENTITY"])
MAX_ID    = float(P["BLAST_MAX_IDENTITY"])
MIN_QCOV  = float(P["BLAST_MIN_QCOV"])
PMIN      = int(P["PRIMER_MIN_LEN"])
PMAX      = int(P["PRIMER_MAX_LEN"])
TM_TGT    = float(P["PRIMER_TARGET_TM"])
P_MMATCH  = int(P["PRIMER_MAX_MISMATCHES"])
CORE_MIN  = int(P["CORE_MIN_BP"])
CORE_MAX  = int(P["CORE_MAX_BP"])
CORE_MID  = float(P["CORE_MAX_IDENTITY"]) / 100
LOC_MIN   = int(P["LOCUS_MIN_BP"])

BLAST_SUBDIR = BLAST_DIR / f"{DIR1.name}_vs_{DIR2.name}"
BLAST_DIR.mkdir(exist_ok=True)
BLAST_SUBDIR.mkdir(exist_ok=True)
(BLAST_SUBDIR / "db").mkdir(exist_ok=True)
RUNS_DIR.mkdir(exist_ok=True)

# ── Nearest-neighbour Tm (SantaLucia 1998, 50mM Na+, 250nM oligo) ────────────

_DH = {"AA":-7.9,"TT":-7.9,"AT":-7.2,"TA":-7.2,"CA":-8.5,"TG":-8.5,"GT":-8.4,
       "AC":-8.4,"CT":-7.8,"AG":-7.8,"GA":-8.2,"TC":-8.2,"CG":-10.6,"GC":-9.8,
       "GG":-8.0,"CC":-8.0}
_DS = {"AA":-22.2,"TT":-22.2,"AT":-20.4,"TA":-21.3,"CA":-22.7,"TG":-22.7,
       "GT":-22.4,"AC":-22.4,"CT":-21.0,"AG":-21.0,"GA":-22.2,"TC":-22.2,
       "CG":-27.2,"GC":-24.4,"GG":-19.9,"CC":-19.9}

def calc_tm(seq):
    seq = seq.upper()
    dH = sum(_DH.get(seq[i:i+2], -8.0) for i in range(len(seq)-1))
    dS = sum(_DS.get(seq[i:i+2],-21.0) for i in range(len(seq)-1))
    for b in (seq[0], seq[-1]):
        dH += 0.1 if b in "GC" else 2.3
        dS += -2.8 if b in "GC" else 4.1
    dS_corr = dS + 0.368 * (len(seq)-1) * math.log(0.05)
    return (dH * 1000) / (dS_corr + 1.987 * math.log(250e-9 / 4.0)) - 273.15

# ── Helpers ───────────────────────────────────────────────────────────────────

def log(msg): print(f"[{msg}]", flush=True)

def read_fasta(path):
    seqs, cur_id, cur_seq = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if cur_id: seqs[cur_id] = "".join(cur_seq)
                cur_id, cur_seq = line[1:].split()[0], []
            else:
                cur_seq.append(line)
    if cur_id: seqs[cur_id] = "".join(cur_seq)
    return seqs

def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgtNn","TGCAtgcaNn"))[::-1]

def idenfrac(a, b):
    pairs = [(x,y) for x,y in zip(a,b) if x!="-" and y!="-"]
    return sum(x.upper()==y.upper() for x,y in pairs)/len(pairs) if pairs else 0.0

# ── Step 1: Gene extraction ───────────────────────────────────────────────────

def extract_genes(genome_dir):
    genome_dir = Path(genome_dir)
    fna = next(genome_dir.glob("*genomic.fna"))
    gff = next(genome_dir.glob("*.gff"))
    out = genome_dir / f"{genome_dir.name}_genes.fasta"

    if out.exists():
        log(f"SKIP gene extraction: {out.name} exists"); return out

    log(f"Extracting genes: {genome_dir.name}")
    genes = {}
    with open(gff) as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.rstrip().split("\t")
            if len(p) < 9 or p[2] != "gene": continue
            a = {k:v for seg in p[8].split(";") if "=" in seg for k,v in [seg.split("=",1)]}
            lt = a.get("locus_tag", a.get("Name", a.get("ID","")))
            genes[lt] = {"seqid":p[0], "start":int(p[3])-1, "end":int(p[4]),
                         "strand":p[6], "gene_id":a.get("Name",a.get("ID",lt)),
                         "product":"hypothetical protein"}

    with open(gff) as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.rstrip().split("\t")
            if len(p) < 9 or p[2] != "mRNA": continue
            a = {k:v for seg in p[8].split(";") if "=" in seg for k,v in [seg.split("=",1)]}
            lt, prd = a.get("locus_tag",""), a.get("product","")
            if lt in genes and prd and prd != "hypothetical protein":
                genes[lt]["product"] = prd

    chrom = read_fasta(fna)
    with open(out, "w") as f:
        for lt, g in genes.items():
            if g["seqid"] not in chrom: continue
            seq = chrom[g["seqid"]][g["start"]:g["end"]]
            if g["strand"] == "-": seq = revcomp(seq)
            f.write(f">{g['gene_id']} {g['seqid']}:{g['start']+1}-{g['end']} "
                    f"strand={g['strand']} product={g['product']}\n")
            for i in range(0, len(seq), 60): f.write(seq[i:i+60]+"\n")

    log(f"  {len(genes)} genes written to {out.name}")
    return out

# ── Step 2: BLAST ─────────────────────────────────────────────────────────────

def run_blast(fasta1, fasta2):
    db       = BLAST_SUBDIR / "db" / "genome2"
    raw      = BLAST_SUBDIR / "blast_raw.tsv"
    filtered = BLAST_SUBDIR / "blast_hits.tsv"

    if filtered.exists():
        log(f"SKIP BLAST: {BLAST_SUBDIR.name}/blast_hits.tsv exists"); return filtered

    if not (BLAST_SUBDIR / "db" / "genome2.nin").exists():
        log("Building BLAST database...")
        subprocess.run(["makeblastdb","-in",str(fasta2),"-dbtype","nucl",
                        "-out",str(db)], check=True, capture_output=True)

    log("Running blastn...")
    fn = "qseqid sseqid pident length qlen slen qcovs evalue bitscore qstart qend sstart send"
    subprocess.run(["blastn","-query",str(fasta1),"-db",str(db),
                    "-out",str(raw),"-outfmt",f"6 {fn}",
                    "-perc_identity",str(MIN_ID),"-qcov_hsp_perc",str(MIN_QCOV),
                    "-max_hsps","1","-max_target_seqs","10",
                    "-num_threads",str(THREADS)], check=True)

    def annots(fa):
        d = {}
        with open(fa) as f:
            for line in f:
                if line.startswith(">"):
                    gid = line[1:].split()[0]
                    d[gid] = line.split("product=",1)[1].strip() if "product=" in line else "hypothetical protein"
        return d

    a1, a2 = annots(fasta1), annots(fasta2)
    fields  = fn.split()
    rows    = []
    with open(raw) as f:
        for row in csv.DictReader(f, delimiter="\t", fieldnames=fields):
            if MIN_ID <= float(row["pident"]) <= MAX_ID:
                row["q_product"] = a1.get(row["qseqid"],"")
                row["s_product"] = a2.get(row["sseqid"],"")
                rows.append(row)
    rows.sort(key=lambda r: float(r["pident"]), reverse=True)

    with open(filtered,"w",newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields+["q_product","s_product"], delimiter="\t")
        w.writeheader(); w.writerows(rows)

    log(f"  {len(rows)} hits in {MIN_ID}–{MAX_ID}% identity range")
    return filtered

# ── Step 3: Alignment + scan (runs in worker processes) ───────────────────────

def process_pair(args):
    """Align one orthologue pair and scan for marker candidates. Top-level for pickling."""
    rank, qid, sid, seq1, seq2, row_meta = args

    # Pairwise alignment via blastn -subject
    with tempfile.NamedTemporaryFile(mode="w",suffix=".fa",delete=False) as q:
        q.write(f">{qid}\n{seq1}\n"); qf = q.name
    with tempfile.NamedTemporaryFile(mode="w",suffix=".fa",delete=False) as s:
        s.write(f">{sid}\n{seq2}\n"); sf = s.name

    r = subprocess.run(["blastn","-query",qf,"-subject",sf,
                        "-outfmt","6 qstart qend sstart send qseq sseq",
                        "-perc_identity","80","-max_hsps","1"],
                       capture_output=True, text=True)
    os.unlink(qf); os.unlink(sf)

    aln = None
    for line in r.stdout.strip().split("\n"):
        p = line.split("\t")
        if len(p) == 6:
            aln = (int(p[0])-1, int(p[2])-1, p[4], p[5]); break
    if aln is None: return []

    qstart, sstart, qa, sa = aln
    ug = [i for i,(a,b) in enumerate(zip(qa,sa)) if a!="-" and b!="-"]
    n  = len(ug)

    candidates = []
    seen_starts = []

    for li in range(n - PMAX - CORE_MIN - PMIN + 1):
        # Find shortest left primer meeting Tm — stop as soon as one is found
        lp = None
        for ll in range(PMIN, PMAX+1):
            if li+ll >= n: break
            lc = ug[li:li+ll]
            lq = "".join(qa[i] for i in lc)
            ls = "".join(sa[i] for i in lc)
            if sum(a!=b for a,b in zip(lq.upper(),ls.upper())) > P_MMATCH: continue
            t = calc_tm(lq)
            if t >= TM_TGT:
                lp = (ll, lq, t, li+ll); break
        if lp is None: continue
        ll, lseq, ltm, core_start = lp

        for cs in range(CORE_MIN, CORE_MAX+1):
            core_end = core_start + cs
            if core_end + PMIN > n: break

            cc = ug[core_start:core_end]
            # Reject if gaps in alignment window spanning core
            if "-" in qa[cc[0]:cc[-1]+1] or "-" in sa[cc[0]:cc[-1]+1]: continue

            cq = "".join(qa[i] for i in cc)
            cs_ = "".join(sa[i] for i in cc)
            if idenfrac(cq, cs_) > CORE_MID: continue

            # Find shortest right primer meeting Tm
            rp = None
            for rl in range(PMIN, PMAX+1):
                if core_end+rl > n: break
                rc = ug[core_end:core_end+rl]
                rq = "".join(qa[i] for i in rc)
                rs = "".join(sa[i] for i in rc)
                if sum(a!=b for a,b in zip(rq.upper(),rs.upper())) > P_MMATCH: continue
                t = calc_tm(rq)
                if t >= TM_TGT:
                    rp = (rl, rq, t, rc); break
            if rp is None: continue
            rl, rseq, rtm, rc = rp

            total = ll + cs + rl
            if total < LOC_MIN: continue

            qs = qstart + ug[li]
            if any(abs(qs - s) <= 10 for s in seen_starts): continue
            seen_starts.append(qs)

            candidates.append({
                "rank": rank, **row_meta,
                "left_primer_len": ll, "left_primer_tm": f"{ltm:.1f}", "left_primer_seq": lseq,
                "core_size_bp": cs, "core_id": f"{idenfrac(cq,cs_)*100:.1f}",
                "right_primer_len": rl, "right_primer_tm": f"{rtm:.1f}", "right_primer_seq": rseq,
                "total_locus_bp": total,
                "core_q_seq": cq, "core_s_seq": cs_,
                "q_locus_start": qs, "q_locus_end": qs+total,
                "s_locus_start": sstart+ug[li], "s_locus_end": sstart+ug[li]+total,
            })

    return candidates

# ── Step 4: Orchestrate parallel scan ─────────────────────────────────────────

def write_report(run_dir, n_candidates):
    with open(run_dir / "run_report.txt", "w") as f:
        f.write(f"Intron Marker Pipeline Run Report\n")
        f.write(f"{'='*40}\n")
        f.write(f"Run time:       {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Genome 1:       {DIR1}\n")
        f.write(f"Genome 2:       {DIR2}\n\n")
        f.write(f"-- BLAST --\n")
        f.write(f"Identity range: {MIN_ID}–{MAX_ID}%\n")
        f.write(f"Min query cov:  {MIN_QCOV}%\n")
        f.write(f"Threads:        {THREADS}\n\n")
        f.write(f"-- Primer design --\n")
        f.write(f"Length range:   {PMIN}–{PMAX} bp\n")
        f.write(f"Target Tm:      {TM_TGT} °C\n")
        f.write(f"Max mismatches: {P_MMATCH}\n\n")
        f.write(f"-- Core/intron --\n")
        f.write(f"Size range:     {CORE_MIN}–{CORE_MAX} bp\n")
        f.write(f"Max identity:   {CORE_MID*100:.0f}%\n\n")
        f.write(f"-- Locus --\n")
        f.write(f"Min total bp:   {LOC_MIN}\n\n")
        f.write(f"-- Results --\n")
        f.write(f"Candidates:     {n_candidates}\n")


def find_candidates(blast_hits, seqs1, seqs2):
    run_dir = RUNS_DIR / datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir.mkdir()
    out_tsv = run_dir / "marker_candidates.tsv"
    out_fa  = run_dir / "marker_candidates.fasta"

    with open(blast_hits) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    log(f"Scanning {len(rows)} orthologue pairs with {WORKERS} workers...")

    # Build work items — only include pairs where both sequences exist
    work = []
    for rank, row in enumerate(rows, 1):
        qid, sid = row["qseqid"], row["sseqid"]
        if qid not in seqs1 or sid not in seqs2: continue
        meta = {k: row.get(k,"") for k in
                ["qseqid","sseqid","q_product","gene_pident","gene_qlen","gene_slen"]}
        meta["qseqid"] = qid; meta["sseqid"] = sid
        work.append((rank, qid, sid, seqs1[qid], seqs2[sid], meta))

    fields = ["rank","qseqid","sseqid","q_product","gene_pident","gene_qlen","gene_slen",
              "left_primer_len","left_primer_tm","left_primer_seq",
              "core_size_bp","core_id",
              "right_primer_len","right_primer_tm","right_primer_seq",
              "total_locus_bp","core_q_seq","core_s_seq",
              "q_locus_start","q_locus_end","s_locus_start","s_locus_end"]

    all_candidates = []
    done = 0
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        futures = {pool.submit(process_pair, w): w[0] for w in work}
        for fut in as_completed(futures):
            all_candidates.extend(fut.result())
            done += 1
            if done % 25 == 0:
                log(f"  {done}/{len(work)} pairs done, {len(all_candidates)} candidates so far")

    all_candidates.sort(key=lambda c: float(c["core_id"]))
    log(f"Found {len(all_candidates)} candidates across {len(work)} pairs")

    with open(out_tsv,"w",newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(all_candidates)
    log(f"TSV -> {out_tsv}")

    with open(out_fa,"w") as f:
        for i, c in enumerate(all_candidates, 1):
            desc = (f"candidate={i} {c['qseqid']} vs {c['sseqid']} "
                    f"core_id={c['core_id']}% primers={c['left_primer_len']}/{c['right_primer_len']}bp "
                    f"Tm={c['left_primer_tm']}/{c['right_primer_tm']}C "
                    f"core={c['core_size_bp']}bp total={c['total_locus_bp']}bp product={c['q_product']}")
            lq = c["left_primer_seq"] + c["core_q_seq"] + c["right_primer_seq"]
            ls = c["left_primer_seq"] + c["core_s_seq"] + c["right_primer_seq"]
            f.write(f">{c['qseqid']}_locus{i} {desc}\n{lq}\n")
            f.write(f">{c['sseqid']}_locus{i} {desc}\n{ls}\n")
    log(f"FASTA -> {out_fa}")
    write_report(run_dir, len(all_candidates))
    log(f"Report -> {run_dir / 'run_report.txt'}")

# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    log("Starting intron marker pipeline")
    fa1 = extract_genes(DIR1)
    fa2 = extract_genes(DIR2)
    blast_hits = run_blast(fa1, fa2)
    log("Loading gene sequences...")
    seqs1 = read_fasta(fa1)
    seqs2 = read_fasta(fa2)
    find_candidates(blast_hits, seqs1, seqs2)
    log("Pipeline complete")

if __name__ == "__main__":
    main()
