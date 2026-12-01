#!/usr/bin/env python3
"""Build CEMG vOTU quality + confidence tier table and Stage-A summary.
high_confidence = (CheckV >= Medium) OR (>=1 geNomad hallmark) OR (VS2 positive)."""
import argparse, re, sys

CONTIG_RE = re.compile(r'(.+_length_\d+_cov_[0-9.]+)')
QUAL_ORDER = {"Complete": 4, "High-quality": 3, "Medium-quality": 2,
              "Low-quality": 1, "Not-determined": 0}

def base_contig(name):
    m = CONTIG_RE.match(name)
    return m.group(1) if m else name

def read_fasta_ids(path):
    ids = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0].strip())
    return ids

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", required=True)
    ap.add_argument("--checkv", required=True)
    ap.add_argument("--genomad", required=True)
    ap.add_argument("--vs2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    rep_ids = read_fasta_ids(a.reps)

    # CheckV per-rep quality (keyed by exact rep id = contig_id column)
    cvq = {}
    with open(a.checkv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cid = f[idx["contig_id"]]
            cvq[cid] = {
                "quality": f[idx.get("checkv_quality", -1)] if "checkv_quality" in idx else "NA",
                "completeness": f[idx.get("completeness", -1)] if "completeness" in idx else "NA",
                "contamination": f[idx.get("contamination", -1)] if "contamination" in idx else "NA",
                "length": f[idx.get("contig_length", -1)] if "contig_length" in idx else "NA",
            }

    # geNomad hallmarks: max n_hallmarks per base contig
    hallmarks = {}
    with open(a.genomad) as fh:
        # summaries were concatenated without headers; detect if first line is a header
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[0] == "seq_name":
                continue
            bc = base_contig(f[0])
            try:
                nh = int(float(f[8]))  # n_hallmarks column
            except (ValueError, IndexError):
                nh = 0
            hallmarks[bc] = max(hallmarks.get(bc, 0), nh)

    # VS2 positive base contigs
    vs2 = set()
    with open(a.vs2) as fh:
        for line in fh:
            s = line.strip()
            if s:
                vs2.add(base_contig(s))

    n_total = len(rep_ids)
    n_mediumplus = n_high = n_vs2 = n_hallmark = 0
    with open(a.out, "w") as out:
        out.write("votu_id\tbase_contig\tcheckv_quality\tcompleteness\tcontamination\t"
                  "length\tn_hallmarks_genomad\tvs2_positive\thigh_confidence\n")
        for rid in rep_ids:
            bc = base_contig(rid)
            q = cvq.get(rid, {"quality": "Not-determined", "completeness": "NA",
                              "contamination": "NA", "length": "NA"})
            nh = hallmarks.get(bc, 0)
            is_vs2 = 1 if bc in vs2 else 0
            mediumplus = QUAL_ORDER.get(q["quality"], 0) >= 2
            hc = 1 if (mediumplus or nh >= 1 or is_vs2) else 0
            if mediumplus:
                n_mediumplus += 1
            if nh >= 1:
                n_hallmark += 1
            if is_vs2:
                n_vs2 += 1
            if hc:
                n_high += 1
            out.write(f"{rid}\t{bc}\t{q['quality']}\t{q['completeness']}\t{q['contamination']}\t"
                      f"{q['length']}\t{nh}\t{is_vs2}\t{hc}\n")

    pct = (100.0 * n_mediumplus / n_total) if n_total else 0.0
    with open(a.summary, "w") as s:
        s.write("STAGE A — CEMG vOTU catalogue summary\n")
        s.write(f"total CEMG vOTUs (reps): {n_total}\n")
        s.write(f"CheckV Medium+ (Complete/High/Medium): {n_mediumplus}  ({pct:.2f}%)\n")
        s.write(f"  -> compare RF: 0.44% medium+\n")
        s.write(f"with >=1 geNomad hallmark: {n_hallmark}\n")
        s.write(f"VS2-positive: {n_vs2}\n")
        s.write(f"high_confidence (Medium+ OR hallmark OR VS2): {n_high}  "
                f"({100.0*n_high/n_total if n_total else 0:.1f}%)\n")
    print(open(a.summary).read())

if __name__ == "__main__":
    main()
