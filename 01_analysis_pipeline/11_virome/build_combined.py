#!/usr/bin/env python3
"""Tag co-clusters as RF-only / CEMG-only / shared and pick the combined-catalogue reps.
aniclust output: <rep_id>\t<comma-separated member ids (incl rep)>."""
import argparse

def load_ids(p):
    with open(p) as fh:
        return set(l.strip() for l in fh if l.strip())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--cemg_ids", required=True)
    ap.add_argument("--rf_ids", required=True)
    ap.add_argument("--membership", required=True)
    ap.add_argument("--reps_list", required=True)
    ap.add_argument("--summary", required=True)
    a = ap.parse_args()

    cemg = load_ids(a.cemg_ids)
    rf = load_ids(a.rf_ids)

    n_cemg_only = n_rf_only = n_shared = 0
    n_unassigned = 0
    unknown_examples = []
    reps = []
    with open(a.clusters) as fh, open(a.membership, "w") as mo:
        mo.write("combined_votu_id\tsource_tag\tn_members\tn_cemg\tn_rf\trep_source\tmembers\n")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts or not parts[0]:
                continue
            rep = parts[0]
            members = parts[1].split(",") if len(parts) > 1 and parts[1] else [rep]
            nc = sum(1 for m in members if m in cemg)
            nr = sum(1 for m in members if m in rf)
            # Members matching neither id set are collected and reported, so id-format drift
            # cannot silently turn every cluster into RF-only.
            n_unknown = sum(1 for m in members if m not in cemg and m not in rf)
            if n_unknown:
                unknown_examples.extend(
                    m for m in members if m not in cemg and m not in rf)
            if nc and nr:
                tag = "shared"; n_shared += 1
            elif nc:
                tag = "CEMG-only"; n_cemg_only += 1
            elif nr:
                tag = "RF-only"; n_rf_only += 1
            else:
                tag = "UNASSIGNED"; n_unassigned += 1
            rep_src = "CEMG" if rep in cemg else ("RF" if rep in rf else "?")
            reps.append(rep)
            mo.write(f"{rep}\t{tag}\t{len(members)}\t{nc}\t{nr}\t{rep_src}\t{','.join(members)}\n")

    with open(a.reps_list, "w") as ro:
        for r in reps:
            ro.write(r + "\n")

    total = len(reps)
    if n_unassigned:
        raise SystemExit(
            f"FATAL: {n_unassigned} of {total} clusters had NO member in either the CEMG "
            f"or the RF id set — the id namespaces have drifted. Examples: "
            f"{unknown_examples[:5]}. Refusing to report '0 CEMG-only vOTUs' as a result.")
    if n_cemg_only == 0:
        print("WARNING: 0 CEMG-only vOTUs. Confirm this is biology and not an id mismatch "
              f"(CEMG ids loaded: {len(cemg)}, RF ids loaded: {len(rf)}).")

    with open(a.summary, "w") as s:
        s.write("STAGE B — combined (CEMG + RF) vOTU catalogue\n")
        s.write(f"combined non-redundant vOTUs: {total}\n")
        s.write(f"CEMG-only (NEW vOTUs CEMG adds, H2): {n_cemg_only}  ({100*n_cemg_only/total:.1f}%)\n")
        s.write(f"shared (retained diversity, H1):     {n_shared}  ({100*n_shared/total:.1f}%)\n")
        s.write(f"RF-only:                             {n_rf_only}  ({100*n_rf_only/total:.1f}%)\n")
    print(open(a.summary).read())

if __name__ == "__main__":
    main()
