from pathlib import Path
import shutil
R=Path('scripts')
P62=R/'62_generate_figure4_main.py'; P55=R/'55_generate_figure4_evolutionary.py'
for p in (P62,P55): shutil.copy(p, str(p)+'.bak_pre1000perm')

edits={
P62:[
 ("intermediate (0≤D<0.5; n=23)","intermediate (0≤D<0.5; n=21)"),
 ('[("mecA",-20,18),("tet(38)",-35,-22),("mepA",-35,14)]','[("mecA",-20,18)]'),
 (r"40 unadjusted reactions (20+20); exploratory,\nnot CC-adjusted. Brownian-compatible 20/40;\nD is not an HGT statistic.",
  r"486 CC-adjusted reactions (476 testable; 10 <10 carriers);\nbands 44 clumped / 52 intermediate / 380 weak; CMH OR stratified by CC;\nD is not an HGT statistic."),
 ("3,699 genomes  |  54/73 AMR genes analyzed  |  40 unadjusted differential metabolic reactions  |  3,699-tip core-genome tree",
  "3,699 genomes  |  52/54 testable AMR genes (mepA, tet(38) near-universal)  |  486 CC-adjusted metabolic reactions (476 testable)  |  3,699-tip core-genome tree"),
],
P55:[
 ('[("mecA", -6, 8), ("tet(38)", -30, -14), ("mepA", -28, 8)]','[("mecA", -6, 8)]'),
 ("54/73 genes with ≥10 carriers; 19 excluded (n<10)",
  "54 AMR genes attempted; 52 testable (mepA, tet(38) near-universal)"),
 (r"40 reactions (20+20); 20/40 Brownian-compatible\nD is not an HGT statistic",
  r"486 CC-adjusted reactions (476 testable); bands 44/52/380\nD is not an HGT statistic"),
 ("54/73 AMR genes with phylogenetic signal  |  40 differential metabolic reactions",
  "52/54 testable AMR genes  |  486 CC-adjusted metabolic reactions (476 testable)"),
]}
for p,pairs in edits.items():
    t=p.read_text()
    for old,new in pairs:
        n=t.count(old); assert n==1, f"{p.name}: expected 1 occurrence, got {n}: {old[:50]}"
        t=t.replace(old,new)
    p.write_text(t); print("patched",p.name)
