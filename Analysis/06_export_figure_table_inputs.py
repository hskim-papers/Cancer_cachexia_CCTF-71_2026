"""Export rebuilt analysis results in the formats used by the figure and table scripts.

Run:
  python 06_export_figure_table_inputs.py

The default destination is output/reproduction_inputs, not the published data folders.
After inspection, use --destination /path/to/CCTF71_GitHub_simple to replace those inputs.
Clinical covariates, purity measurements, display metadata and bootstrap states are read
from the existing Tables/data folder. They are public processed inputs, not inferred here.
"""
from pathlib import Path
import argparse, shutil
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
KEYS=['id','dataset','cohort','patient','subtype','group']
PATHWAYS=['REACTOME_TAK1_DEPENDENT_IKK_AND_NF_KAPPA_B_ACTIVATION','REACTOME_THE_NLRP3_INFLAMMASOME']

def write(frame,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    frame.to_csv(path,index=False)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--package',type=Path,default=HERE.parent)
    parser.add_argument('--destination',type=Path,default=HERE/'output/reproduction_inputs')
    args=parser.parse_args();source=args.package/'Tables/data';target=args.destination/'Tables/data'
    target.mkdir(parents=True,exist_ok=True)
    scores=HERE/'output/scores'
    ref=pd.read_csv(scores/'patient_CCTF_GSVA_reference.csv')
    classified=ref[ref.subtype.notna()].copy()
    cols=KEYS+['gsva','GSVA_z']
    write(classified[cols],target/'cctf_scores_classified.csv')
    write(ref[['dataset','cohort','patient','subtype','gsva']],args.destination/'Figure_1/figure1_data.csv')
    expression=pd.read_csv(scores/'CCTF_expression.csv.gz')
    write(expression,args.destination/'Figure_2/figure2_expression.csv.gz')
    for path in [args.destination/'Figure_2/gene_categories.csv',target/'gene_categories.csv']:
        path.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(HERE/'manifests/cctf_genes.csv',path)
    profile=pd.read_csv(scores/'CCTF_gene_profiles.csv')
    genes=(HERE/'manifests/profile_genes.txt').read_text().splitlines()
    profile=profile[['dataset','group',*genes]]
    write(profile,target/'cctf_gene_profiles.csv');write(profile,args.destination/'Figure_5/figure5_profiles.csv')
    estimates=pd.read_csv(scores/'patient_ESTIMATE_scores.csv')
    write(classified[cols].merge(estimates[['id','ImmuneScore','StromalScore']],on='id',validate='one_to_one'),target/'patient_estimate_scores.csv')
    covariates=pd.read_csv(source/'patient_covariates.csv')
    extra=[c for c in covariates if c not in cols]
    cov=classified[cols].merge(covariates[['id',*extra]],on='id',how='left',validate='one_to_one')
    write(cov,target/'patient_covariates.csv')
    blocks=[]
    for block in ['TCGA','CPTAC_COAD','CPTAC_HNSC','CPTAC_LUAD','CPTAC_PAAD','CPTAC_STAD']:
        d=pd.read_csv(scores/f'{block}_GSVA.csv.gz')
        if not any(c.startswith('REACTOME_') for c in d):raise ValueError('Run 02_calculate_scores.R in all mode before exporting')
        blocks.append(d)
    all_scores=pd.concat(blocks,ignore_index=True)
    if not all_scores.id.is_unique:raise ValueError('Duplicate score IDs')
    original=[c for c in all_scores if c.startswith('REACTOME_')]
    excluded=[c for c in all_scores if c.startswith('EXCLUDED__')]
    for names,filename,rename in [(original,'reactome_scores_original.csv.gz',{}),(excluded,'reactome_scores_excluded.csv.gz',{c:c.removeprefix('EXCLUDED__') for c in excluded})]:
        d=ref[KEYS].merge(all_scores[['id',*names]],on='id',validate='one_to_one').rename(columns=rename)
        if d[list(rename.values()) if rename else names].isna().any().any():raise ValueError('Incomplete pathway scores')
        write(d,target/filename)
    for ds in ['TCGA','CPTAC']:
        cols_null=['CCTF71']+[c for c in all_scores if c.startswith('NULL_')]
        d=ref.loc[ref.dataset.eq(ds),['id']].merge(all_scores[['id',*cols_null]],on='id',validate='one_to_one')
        write(d,target/f'{ds}_random_set_scores.csv.gz')
    selected=classified[KEYS].merge(all_scores[['id',*PATHWAYS]],on='id',validate='one_to_one')
    write(selected,target/'selected_pathway_scores.csv.gz')
    plotting=selected.drop(columns='id').rename(columns={c:'Full__'+c for c in PATHWAYS})
    write(plotting,args.destination/'Figure_4/figure4_data.csv.gz')
    write(plotting,args.destination/'Figure_S1/figure_s1_data.csv.gz')
    shutil.copy2(scores/'reactome_gene_overlap.csv',target/'reactome_gene_overlap.csv')
    contributions=[];gene_counts=[]
    for co in ['COAD','HNSC','LUAD','PAAD','STAD']:
        folder=HERE/'output/bayesprism'/co
        contributions.append(pd.read_csv(folder/'patient_contributions.csv.gz'))
        gene_counts.append(pd.read_csv(folder/'TCGA_gene_counts.csv.gz'))
    rna=pd.concat(contributions,ignore_index=True)
    if rna[['id','axis']].duplicated().any():raise ValueError('Duplicate RNA estimates')
    write(rna.drop(columns='evaluation_patient',errors='ignore'),target/'patient_rna_contributions.csv.gz')
    write(rna,args.destination/'Figure_3/figure3_data.csv.gz')
    write(pd.concat(gene_counts,ignore_index=True),target/'TCGA_updated_gene_counts.csv.gz')
    wide=rna.pivot(index=['dataset','cohort','patient','id','subtype','group'],columns='axis',values='theta_final').add_prefix('theta_').reset_index()
    old=pd.read_csv(source/'rna_benchmarks.csv')
    measure=[c for c in old if c not in KEYS and not c.startswith('theta_') and c not in ['ImmuneScore','StromalScore']]
    benchmark=wide.merge(old[['dataset','cohort','patient',*measure]],on=['dataset','cohort','patient'],how='left',validate='one_to_one')
    benchmark=benchmark.merge(estimates[['id','ImmuneScore','StromalScore']],on='id',how='left',validate='one_to_one')
    benchmark['theta_immune']=benchmark[['theta_myeloid','theta_TNK','theta_Bcell']].sum(axis=1)
    benchmark['theta_stromal_broad']=benchmark[['theta_CAF','theta_endo']].sum(axis=1)
    write(benchmark,target/'rna_benchmarks.csv')
    stellate=HERE/'output/bayesprism/PAAD_stellate/patient_contributions.csv.gz'
    if not stellate.exists():raise FileNotFoundError('Run the pancreatic stellate sensitivity before exporting all supplementary inputs')
    d=pd.read_csv(stellate)
    write(d[['dataset','cohort','patient','id','axis','theta_final','updated_count','updated_pct']],target/'pancreas_seven_cell_patients.csv')
    for name in ['key_gsva_contrasts.csv','pathway_bootstrap_states.json','s18_workbook_style.json','reference_sources.csv','reference_annotations.csv']:
        if (source/name).resolve()!=(target/name).resolve():shutil.copy2(source/name,target/name)
    print('Exported input files to',args.destination)

if __name__=='__main__':main()
