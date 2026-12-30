#!/usr/bin/env python3
"""Build panel-level entry scripts and exact-title outputs for the release."""
from pathlib import Path
import json, os, shutil

ROOT=Path('/home/benson/Documents/s_aureus_large_scale')
PKG=ROOT/'Manuscript'/'Figures_Final_Ready'
PAN=PKG/'Panels'; SUP=PKG/'Supplementary'; TAB=PKG/'Tables'
SCR=PKG/'Scripts'; MAST=SCR/'masters'
for d in (SCR/'panels',SCR/'supplementary',SCR/'tables'): d.mkdir(parents=True,exist_ok=True)

# old panel filename -> (new stem, master list, extraction)
# extraction: ('copy', old_path) or ('crop', full_png, [x0,y0,x1,y1])
panels={
 'Figure1A_Study_design_and_genomic_data_integration':
  ('Figure 1A_Study design and genomic data integration',['Figure1/68_generate_figure1_refined.py'],
   ('crop','figures/main/Figure1_mechanistic_architecture.png',[0,.045,1,.512])),
 'Figure1B_Integrated_mechanistic_model_of_MRSA_MSSA_metabolic_divergence':
  ('Figure 1B_Integrated mechanistic model of MRSA–MSSA metabolic divergence (hypothesis)',['Figure1/68_generate_figure1_refined.py'],
   ('crop','figures/main/Figure1_mechanistic_architecture.png',[0,.515,1,.995])),
 'Figure2A_Reaction_divergence_after_CC_adjustment':
  ('Figure 2A_Reaction divergence after CC adjustment',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2A_reaction_divergence.png')),
 'Figure2B_Functional_classes_of_CC_adjusted_reactions':
  ('Figure 2B_Functional classes of CC-adjusted reactions',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2B_functional_classes.png')),
 'Figure2B1_Functional_class_counts':
  ('Figure 2B1_Functional class counts',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2B1_functional_class_counts.png')),
 'Figure2B2_Functional_class_enrichment':
  ('Figure 2B2_Proportion significant (tested background)',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2B2_functional_class_enrichment.png')),
 'Figure2C_Within_CC_MRSA_MSSA_differences':
  ('Figure 2C_Within-CC MRSA–MSSA differences',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2C_within_CC.png')),
 'Figure2D_Reaction_repertoire_size':
  ('Figure 2D_Reaction repertoire size',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2D_repertoire_size.png')),
 'Figure2E_Predicted_growth_capacity_in_silico':
  ('Figure 2E_Predicted growth capacity (in silico)',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2E_predicted_growth.png')),
 'Figure2F_Lineage_adjustment_reshapes_the_reaction_signal':
  ('Figure 2F_Lineage adjustment reshapes the reaction signal',['Figure2/35_generate_figure2_v3.py','Figure2/36_export_figure2_panels.py'],
   ('copy','figures/main/figure_2/labeled/Figure2F_lineage_flow.png')),
 'Figure3A_Acquired_AMR_determinant_prevalence_in_MRSA_and_MSSA':
  ('Figure 3A_Acquired AMR determinant prevalence in MRSA and MSSA',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3A_acquired_AMR.png')),
 'Figure3B_AMR_associated_gene_prevalence_by_antimicrobial_class':
  ('Figure 3B_AMR-associated gene prevalence by antimicrobial class',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3B_class_annotations.png')),
 'Figure3C_SCCmec_type_distribution_across_major_clonal_complexes':
  ('Figure 3C_SCCmec type distribution across major clonal complexes',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3C_sccmec_cc.png')),
 'Figure3D_AMR_profiles_and_SCCmec_composition':
  ('Figure 3D_AMR profiles and SCCmec composition',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3D_AMR_profiles_SCCmec.png')),
 'Figure3D1_Profile_size':
  ('Figure 3D1_Profile size',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3D1_profile_size.png')),
 'Figure3D2_MRSA_MSSA':
  ('Figure 3D2_MRSA–MSSA',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3D2_MRSA_MSSA.png')),
 'Figure3D3_AMR_genes':
  ('Figure 3D3_AMR genes',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3D3_AMR_genes.png')),
 'Figure3D4_SCCmec_composition':
  ('Figure 3D4_SCCmec composition',['Figure3/51_generate_figure3_v5.py','Figure3/53_export_figure3_panels.py'],
   ('copy','figures/main/figure_3/labeled/Figure3D4_SCCmec_composition.png')),
 'Figure4A_Phylogenetic_signal_of_AMR_genes':
  ('Figure 4A_Phylogenetic signal of AMR genes',['Figure4/62_generate_figure4_main.py'],
   ('crop','figures/main/Figure4_phylogenetic_structure.png',[0,.04,.49,.43])),
 'Figure4B_Phylogenetic_signal_of_differential_metabolic_reactions':
  ('Figure 4B_Phylogenetic signal of differential metabolic reactions',['Figure4/62_generate_figure4_main.py'],
   ('crop','figures/main/Figure4_phylogenetic_structure.png',[.49,.04,1,.43])),
 'Figure4C_Core_genome_phylogeny_annotated_with_selected_traits':
  ('Figure 4C_Core-genome phylogeny annotated with selected traits (n = 3,699 genomes)',['Figure4/66_generate_figure4_panelC_circular.py'],
   ('copy','figures/main/Figure4C_phylogeny.png')),
 'Figure5A_Clonal_complex_distribution':
  ('Figure 5A_Clonal-complex distribution',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[0,.04,.49,.245])),
 'Figure5B_MLST_sequence_type_distribution':
  ('Figure 5B_MLST sequence-type distribution',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[.49,.04,1,.245])),
 'Figure5C_spa_type_distribution':
  ('Figure 5C_spa-type distribution',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[0,.25,.49,.50])),
 'Figure5D_Population_typing_coverage':
  ('Figure 5D_Population-typing coverage (n=3,699)',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[.49,.25,1,.50])),
 'Figure5E_Study_collection_geography':
  ('Figure 5E_Study-collection geography (n=3,369 with country)',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[0,.51,.49,.72])),
 'Figure5F_Top_15_countries':
  ('Figure 5F_Top 15 countries',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[.49,.51,1,.72])),
 'Figure5G_Annual_collection_by_host':
  ('Figure 5G_Annual collection by host (n=3,321 with year)',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[0,.74,.49,.965])),
 'Figure5H_Host_distribution':
  ('Figure 5H_Host distribution (n=3,699)',['Figure5/57_generate_figure5_population_geography.py'],
   ('crop','figures/main/Figure5_population_geography.png',[.49,.74,1,.965])),
}
# old panel filenames (current) -> new stems
for old,(new,masters,extract) in panels.items():
    oldp=PAN/(old+'.png'); newp=PAN/(new+'.png')
    if oldp.exists():
        oldp.rename(newp)
# supplementary old -> new and script names
supps={
 'FigureS1_genome_quality':('Figure S1_Genome collection and quality assessment of 3,699 S. aureus genomes',['Supplementary/03_generate_figure1.py']),
 'FigureS2_mecc_metabolic_exploratory':('Figure S2_Exploratory MecC vs mecA+ metabolic comparison',['Figure2/31_generate_figure2_supplements.py']),
 'FigureS3_unadjusted_metabolic_divergence':('Figure S3_Unadjusted reaction divergence and top reaction differences',['Figure2/31_generate_figure2_supplements.py']),
 'FigureS4_sccmec_profiles_distribution':('Figure S4_SCCmec determinant profiles and SCCmec type distribution',['Figure3/45_generate_figure3_supplements_v3.py']),
 'FigureS5_excluded_determinants':('Figure S5_Widespread–intrinsic and regulatory determinants excluded from acquired-gene panels',['Figure3/45_generate_figure3_supplements_v3.py']),
 'FigureS6_cc_adjusted_amr_genes':('Figure S6_CC-adjusted MRSA–MSSA associations of acquired AMR genes',['Figure3/45_generate_figure3_supplements_v3.py']),
 'FigureS7_sccmec_diversity':('Figure S7_SCCmec diversity within major clonal complexes',['Figure3/45_generate_figure3_supplements_v3.py']),
 'FigureS8_acquired_amr_burden':('Figure S8_Acquired AMR burden in MRSA and MSSA',['Figure3/45_generate_figure3_supplements_v3.py']),
 'FigureS9_mecA_selection':('Figure S9_Exploratory codon-level selection in mecA',['Figure4/63_generate_figure4_supplements.py']),
 'FigureS10_mecA_proximity':('Figure S10_Genomic proximity of resistance markers to mecA',['Figure4/63_generate_figure4_supplements.py']),
 'FigureS11_blaZ_negative':('Figure S11_Distribution of blaZ-negative MRSA across sequence types',['Figure4/63_generate_figure4_supplements.py']),
 'FigureS12_mecc_architecture':('Figure S12_MecC genomic architecture and SCCmec XI association in nine MecC-only genomes',['Supplementary/69_generate_figureS12_mecc_architecture.py']),
 'FigureS13_core_tree_support':('Figure S13_Support summary for the 3,699-tip core-genome tree',['Supplementary/70_generate_figureS13_tree_support.py']),
}
for old,(new,masters) in supps.items():
    for ext in ('png','pdf','svg'):
        op=SUP/(old+'.'+ext); np=SUP/(new+'.'+ext)
        if op.exists(): op.rename(np)
# table old -> new
tabmap={
 'Supplementary_Table_S1_ST_sensitivity.xlsx':'Table S1_ST-stratified metabolic sensitivity analysis.xlsx',
 'Supplementary_Table_S1_ST_sensitivity_significant.csv':'Table S1_ST-stratified metabolic sensitivity analysis_significant.csv',
 'Supplementary_Table_S1_ST_sensitivity_full.csv':'Table S1_ST-stratified metabolic sensitivity analysis_full.csv',
}
for old,new in tabmap.items():
    p=TAB/old
    if p.exists(): p.rename(TAB/new)

# Build runner config
config={'panels':{},'supplementary':{},'tables':{}}
for old,(new,masters,extract) in panels.items():
    cfg={'output':new+'.png','masters':masters}
    if extract[0]=='copy': cfg['source']=extract[1]
    else: cfg['crop_source']=extract[1]; cfg['crop']=extract[2]
    config['panels'][new]=cfg
for old,(new,masters) in supps.items():
    config['supplementary'][new+'.png']={'output':new+'.png','masters':masters,'source':f'figures/supplementary/{old}.png'}
config['tables']['Table S1_ST-stratified metabolic sensitivity analysis.xlsx']={
 'outputs':[
  ['results/metabolic_ST_adjusted_association.tsv',None], # handled by master + copy below
 ]}
# table: run 71, copy all outputs
config['tables']={'Table S1_ST-stratified metabolic sensitivity analysis':{
 'master':'Tables/71_build_st_sensitivity_table.py',
 'outputs':[
  ['figures/supplementary_tables/Supplementary_Table_S1_ST_sensitivity.xlsx','Table S1_ST-stratified metabolic sensitivity analysis.xlsx'],
  ['figures/supplementary_tables/Supplementary_Table_S1_ST_sensitivity_significant.csv','Table S1_ST-stratified metabolic sensitivity analysis_significant.csv'],
  ['figures/supplementary_tables/Supplementary_Table_S1_ST_sensitivity_full.csv','Table S1_ST-stratified metabolic sensitivity analysis_full.csv']]}}
(SCR/'panel_config.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
# runner
(SCR/'_panel_runner.py').write_text('''#!/usr/bin/env python3
"""Shared runner: regenerate the full figure(s), then extract the requested panel."""
from pathlib import Path
import json, shutil, subprocess, sys
from PIL import Image

HERE=Path(__file__).resolve().parent
ROOT=Path(__file__).resolve().parents[3]
MASTERS=HERE/"masters"
PKG=ROOT/"Manuscript"/"Figures_Final_Ready"
CONFIG=json.loads((HERE/"panel_config.json").read_text())

def _run_master(rel):
    m=MASTERS/rel
    if not m.exists(): raise FileNotFoundError(m)
    subprocess.run([sys.executable,str(m)],cwd=str(ROOT),check=True)

def render_panel(name):
    cfg=CONFIG["panels"][name]
    for m in cfg["masters"]: _run_master(m)
    out=PKG/"Panels"/cfg["output"]
    if "crop" in cfg:
        im=Image.open(ROOT/cfg["crop_source"]); w,h=im.size
        x0,y0,x1,y1=[int(v*d) for v,d in zip(cfg["crop"],(w,h,w,h))]
        im.crop((x0,y0,x1,y1)).save(out)
    else:
        shutil.copy2(ROOT/cfg["source"],out)
    print("saved",out)

def render_supp(name):
    cfg=CONFIG["supplementary"][name]
    for m in cfg["masters"]: _run_master(m)
    out=PKG/"Supplementary"/cfg["output"]
    shutil.copy2(ROOT/cfg["source"],out)
    print("saved",out)

def render_table(name):
    cfg=CONFIG["tables"][name]
    _run_master(cfg["master"])
    for src,dst in cfg["outputs"]:
        shutil.copy2(ROOT/src,PKG/"Tables"/dst)
    print("saved table",name)
''',encoding='utf-8')
# panel entry scripts
for old,(new,masters,extract) in panels.items():
    p=SCR/'panels'/(new+'.py')
    p.write_text('#!/usr/bin/env python3\nfrom pathlib import Path\nimport sys\nsys.path.insert(0, str(Path(__file__).resolve().parents[1]))\nfrom _panel_runner import render_panel\nrender_panel(Path(__file__).stem)\n',encoding='utf-8')
    p.chmod(0o755)
# supplement entry scripts
for old,(new,masters) in supps.items():
    p=SCR/'supplementary'/(new+'.py')
    p.write_text('#!/usr/bin/env python3\nfrom pathlib import Path\nimport sys\nsys.path.insert(0, str(Path(__file__).resolve().parents[1]))\nfrom _panel_runner import render_supp\nrender_supp(Path(__file__).stem+".png")\n',encoding='utf-8')
    p.chmod(0o755)
# table entry
p=SCR/'tables'/'Table S1_ST-stratified metabolic sensitivity analysis.py'
p.write_text('#!/usr/bin/env python3\nfrom pathlib import Path\nimport sys\nsys.path.insert(0, str(Path(__file__).resolve().parents[1]))\nfrom _panel_runner import render_table\nrender_table(Path(__file__).stem)\n',encoding='utf-8')
p.chmod(0o755)
print('panels',len(panels),'supps',len(supps))
