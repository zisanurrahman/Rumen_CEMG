#!/usr/bin/env python3
"""Aggregate 107 per-sample CoverM outputs into the Stage C deliverables:
  - votu_abundance_matrix.tsv : vOTU x 107 samples RPKM  (+ source_tag col)
  - votu_detection_matrix.tsv : vOTU x 107 samples binary (covered_fraction>=0.75)
  - sample_metadata.tsv       : sample -> type(CEMG/RF), cow, media
CoverM contig columns: contig(1) rpkm(2) covered_fraction(3) count(4) length(5)."""
import argparse, os, re

DET = 0.75

def parse_meta(meta_path):
    samples = []  # (type, sid, cow, media) in file order
    with open(meta_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            typ, sid = p[0], p[1]
            m = re.match(r"(C\d+)", sid)
            cow = m.group(1) if m else "NA"
            if typ.upper() == "RF":
                media = "RF"
            else:
                media = re.sub(r"^C\d+_", "", sid)
            samples.append((typ, sid, cow, media))
    return samples

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", required=True)
    ap.add_argument("--covermdir", required=True)
    ap.add_argument("--membership", required=True)
    ap.add_argument("--out_rpkm", required=True)
    ap.add_argument("--out_det", required=True)
    ap.add_argument("--out_meta", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    samples = parse_meta(a.meta)
    sids = [s[1] for s in samples]

    # source tags
    tag = {}
    with open(a.membership) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                tag[p[0]] = p[1]

    rpkm = {}; cov = {}; order = []
    missing = []
    no_libsize = []
    for typ, sid, cow, media in samples:
        f = os.path.join(a.covermdir, f"{sid}.tsv")
        if not os.path.exists(f):
            missing.append(sid); continue
        # CoverM's own `rpkm` divides by reads mapped to the catalogue, so a sample that recruits
        # poorly gets every vOTU's RPKM inflated and CEMG-plate vs RF abundances are not on the
        # same scale. When c1_abundance.sh has written <sid>.libsize, RPKM is recomputed as
        # count * 1e9 / (library_size * length).
        libf = os.path.join(a.covermdir, f"{sid}.libsize")
        lib = None
        if os.path.exists(libf):
            try:
                lib = int(open(libf).read().split("\t")[1])
            except (IndexError, ValueError):
                lib = None
        if lib is None:
            no_libsize.append(sid)

        with open(f) as fh:
            fh.readline()
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                v = p[0]
                try:
                    r = float(p[1]); c = float(p[2])
                except ValueError:
                    continue
                if lib:
                    # cols: contig(1) rpkm(2) covered_fraction(3) count(4) length(5)
                    try:
                        cnt = float(p[3]); ln = float(p[4])
                        if ln > 0:
                            r = cnt * 1e9 / (lib * ln)
                    except (IndexError, ValueError):
                        pass
                if v not in rpkm:
                    rpkm[v] = {}; cov[v] = {}; order.append(v)
                rpkm[v][sid] = r; cov[v][sid] = c

    if no_libsize:
        print(f"WARNING: {len(no_libsize)} sample(s) have no .libsize sidecar; their RPKM is "
              f"CoverM's mapped-read-normalised value and is NOT comparable to the rest: "
              f"{no_libsize[:5]}")
    if no_libsize and len(no_libsize) < len(samples):
        raise SystemExit("FATAL: MIXED RPKM denominators across samples (some library-size "
                         "normalised, some mapped-read normalised). Re-run c1_abundance.sh for "
                         "the samples above, or drop them — do not build a mixed matrix.")

    with open(a.out_meta, "w") as mo:
        mo.write("sample\ttype\tcow\tmedia\n")
        for typ, sid, cow, media in samples:
            mo.write(f"{sid}\t{typ}\t{cow}\t{media}\n")

    with open(a.out_rpkm, "w") as ro, open(a.out_det, "w") as do:
        hdr = "vOTU\tsource_tag\t" + "\t".join(sids) + "\n"
        ro.write(hdr); do.write(hdr)
        for v in order:
            rr = [rpkm[v].get(s, 0.0) for s in sids]
            cc = [cov[v].get(s, 0.0) for s in sids]
            t = tag.get(v, "NA")
            ro.write(v + "\t" + t + "\t" + "\t".join(f"{x:.4f}" for x in rr) + "\n")
            do.write(v + "\t" + t + "\t" + "\t".join("1" if c >= DET else "0" for c in cc) + "\n")

    # summary
    cemg_s = [s for (t, s, c, m) in samples if t.upper() != "RF"]
    rf_s = [s for (t, s, c, m) in samples if t.upper() == "RF"]
    def det_in(v, ss): return any(cov[v].get(s, 0) >= DET for s in ss)
    cemg_only = sum(1 for v in order if det_in(v, cemg_s) and not det_in(v, rf_s))
    rf_only = sum(1 for v in order if det_in(v, rf_s) and not det_in(v, cemg_s))
    both = sum(1 for v in order if det_in(v, cemg_s) and det_in(v, rf_s))
    with open(a.summary, "w") as s:
        s.write("STAGE C — abundance/detection matrix\n")
        s.write(f"vOTUs in matrix: {len(order)}\n")
        s.write(f"samples: {len(sids)} (CEMG={len(cemg_s)}, RF={len(rf_s)})\n")
        s.write(f"missing per-sample coverm files: {len(missing)} {missing}\n")
        s.write(f"read-mapping detection (covfrac>=0.75):\n")
        s.write(f"  CEMG-only: {cemg_only}\n  RF-only: {rf_only}\n  both: {both}\n")
    print(open(a.summary).read())

if __name__ == "__main__":
    main()
