import csv

# 1. CC-adjusted significant reaction IDs
cc_ids = set()
with open("results/metabolic_CC_adjusted_association.tsv") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        if (row.get("direction") or "").strip() != "Not significant":
            cc_ids.add(row["reaction"].strip())
print("CC-adjusted significant reactions:", len(cc_ids))

# 2. Subset reaction_presence_absence.tsv to those columns, normalize genome IDs
with open("results/reaction_presence_absence.tsv") as f, \
     open("results/CC_adjusted_486_reactions.tsv", "w", newline="") as o:
    r = csv.reader(f, delimiter="\t")
    hdr = next(r)
    keep = [0] + [i for i, h in enumerate(hdr) if i > 0 and h.strip() in cc_ids]
    print("columns kept (incl genome):", len(keep))
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow([hdr[i] for i in keep])
    n = 0
    for row in r:
        parts = row[0].split("_")
        bare = "_".join(parts[:2]) if len(parts) >= 2 else row[0]
        w.writerow([bare] + [row[i] for i in keep[1:]])
        n += 1
print("wrote results/CC_adjusted_486_reactions.tsv  genomes:", n)
