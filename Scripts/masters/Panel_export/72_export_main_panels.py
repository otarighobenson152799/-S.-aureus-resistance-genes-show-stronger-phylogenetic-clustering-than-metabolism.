#!/usr/bin/env python3
"""Export named main-figure panels from the canonical full-figure PNGs."""
from pathlib import Path
from PIL import Image

ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
OUT=ROOT/"Manuscript"/"Figures_Final_Ready"/"Panels"
OUT.mkdir(parents=True,exist_ok=True)

def crop(src,box,name):
    im=Image.open(src)
    w,h=im.size
    x0,y0,x1,y1=[int(v*d) for v,d in zip(box,(w,h,w,h))]
    im.crop((x0,y0,x1,y1)).save(OUT/name)

# Figure 1 (A/B stacked)
crop(ROOT/"figures/main/Figure1_mechanistic_architecture.png",(0,.045,1,.512),
     "Figure1A_Study_design_and_genomic_data_integration.png")
crop(ROOT/"figures/main/Figure1_mechanistic_architecture.png",(0,.515,1,.995),
     "Figure1B_Integrated_mechanistic_model_of_MRSA_MSSA_metabolic_divergence.png")
# Figure 4 A/B (top row)
crop(ROOT/"figures/main/Figure4_phylogenetic_structure.png",(0,.04,.49,.43),
     "Figure4A_Phylogenetic_signal_of_AMR_genes.png")
crop(ROOT/"figures/main/Figure4_phylogenetic_structure.png",(.49,.04,1,.43),
     "Figure4B_Phylogenetic_signal_of_differential_metabolic_reactions.png")
# Figure 5 A-H (4 rows x 2 cols)
ys=[(.04,.245),(.25,.50),(.51,.72),(.74,.965)]
left_labels=["Figure5A_Clonal_complex_distribution.png","Figure5C_spa_type_distribution.png","Figure5E_Study_collection_geography.png","Figure5G_Annual_collection_by_host.png"]
right_labels=["Figure5B_MLST_sequence_type_distribution.png","Figure5D_Population_typing_coverage.png","Figure5F_Top_15_countries.png","Figure5H_Host_distribution.png"]
for (y0,y1),ln,rn in zip(ys,left_labels,right_labels):
    crop(ROOT/"figures/main/Figure5_population_geography.png",(0,y0,.49,y1),ln)
    crop(ROOT/"figures/main/Figure5_population_geography.png",(.49,y0,1,y1),rn)
print("panel export complete")
