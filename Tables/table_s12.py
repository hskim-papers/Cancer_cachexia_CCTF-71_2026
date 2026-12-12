"""Reproduce Supplementary Table S12. Subtype differences in CCTF RNA contributions after top-gene exclusion in TCGA.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s12.py

Required inputs relative to this script:
    data/TCGA_updated_gene_counts.csv.gz: TCGA patient-by-gene posterior counts in the six cell types.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S12/ (S12.html, S12.tsv, S12.csv, and full-precision values).
S18 also creates Supplementary_Table_S18.xlsx.
Data snapshot: 12 December 2026.
"""

from pathlib import Path
import csv, html, itertools, json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

COHORTS = ['TCGA', 'CPTAC']
CANCERS = ['COAD', 'HNSC', 'LUAD', 'PAAD', 'STAD']
ORGANS = dict(zip(CANCERS, ['Colon', 'Head and neck', 'Lung', 'Pancreas', 'Gastric']))
AXES = ['malignant', 'CAF', 'myeloid', 'TNK', 'Bcell', 'endo']
CELL_LABELS = dict(zip(AXES, ['Tumor epithelial', 'Fibroblasts', 'Myeloid', 'T/NK', 'B cell', 'Endothelial']))
GROUPS = {'G1':['COAD:CMS1','LUAD:PI','STAD:EBV','STAD:MSI'], 'G2':['HNSC:Classical','LUAD:PP','STAD:CIN']}
PATHWAYS = {'G1':'REACTOME_TAK1_DEPENDENT_IKK_AND_NF_KAPPA_B_ACTIVATION', 'G2':'REACTOME_THE_NLRP3_INFLAMMASOME'}

DATA_DIR = Path(__file__).with_name('data')
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S12'
TABLE_ID = 'S12'
CAPTION = 'Supplementary Table S12. Subtype differences in CCTF RNA contributions after top-gene exclusion in TCGA.'
HEADERS = ['Cancer type', 'Cell type', 'Full 62 genes', 'Top 1 removed', 'Top 5 removed']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def p_text(p):
    if p >= .001:
        return f'{p:.3f}'
    value, exponent = f'{p:.2e}'.split('e')
    exponent = str(int(exponent)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return value + ' × 10' + exponent


def export_table(rows, values):
    OUTPUT_DIR.mkdir(exist_ok=True)
    with (OUTPUT_DIR/(TABLE_ID+'.tsv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f,delimiter='\t').writerows([HEADERS]+rows)
    with (OUTPUT_DIR/(TABLE_ID+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f).writerows([HEADERS]+rows)
    if values is not None:
        values.to_csv(OUTPUT_DIR/(TABLE_ID+'_values.csv'),index=False)
    tags=[]
    for i,row in enumerate([HEADERS]+rows):
        tag='th' if i==0 else 'td'
        tags.append('<tr>'+''.join(f'<{tag}>{html.escape(str(v))}</{tag}>' for v in row)+'</tr>')
    style='body{font:14px Arial;color:#111;margin:30px}table{border-collapse:collapse;width:100%}th,td{border-bottom:1px solid #bbb;padding:7px;text-align:left;vertical-align:top;white-space:pre-line}th{background:#f2f2f2}h1{font-size:17px}'
    page='<!doctype html><meta charset="utf-8"><style>'+style+'</style><h1>'+html.escape(CAPTION)+'</h1><table>'+''.join(tags)+'</table>'
    (OUTPUT_DIR/(TABLE_ID+'.html')).write_text(page,encoding='utf-8')
    print('Created',TABLE_ID,'in',OUTPUT_DIR)


def gene_ranking():
    g=read('TCGA_updated_gene_counts.csv.gz');g['mass']=g[AXES].sum(axis=1)
    g['share']=100*g.mass/g.groupby('id').mass.transform('sum')
    ranking=g.groupby(['cohort','gene']).share.mean().rename('mean_share_pct').reset_index().sort_values(['cohort','mean_share_pct','gene'],ascending=[True,False,True])
    ranking['rank']=ranking.groupby('cohort').cumcount()+1
    return g,ranking


def gene_exclusion():
    g,ranking=gene_ranking();meta=g[['dataset','cohort','id','subtype']].drop_duplicates().set_index('id');frames=[]
    for scenario,n in [('full62',0),('drop_top1',1),('drop_top5',5)]:
        excluded=set(map(tuple,ranking.loc[ranking['rank']<=n,['cohort','gene']].values))
        keep=~g[['cohort','gene']].apply(tuple,axis=1).isin(excluded)
        counts=g[keep].groupby('id')[AXES].sum();pct=100*counts.div(counts.sum(axis=1),axis=0)
        d=meta.join(pct).reset_index().melt(id_vars=['dataset','cohort','id','subtype'],value_vars=AXES,var_name='axis',value_name='pct')
        d['scenario']=scenario;frames.append(d)
    return pd.concat(frames,ignore_index=True)


def table_s12():
    d=gene_exclusion();records=[];rows=[]
    for co in CANCERS:
        for axis in AXES:
            values=[]
            for scenario in ['full62','drop_top1','drop_top5']:
                block=d[d.cohort.eq(co)&d.axis.eq(axis)&d.scenario.eq(scenario)]
                h,p=stats.kruskal(*[x.pct for _,x in block.groupby('subtype')]);values.append(p_text(p))
                records.append(dict(cohort=co,axis=axis,scenario=scenario,H=h,P=p))
            rows.append([co,CELL_LABELS[axis],*values])
    return rows,pd.DataFrame(records)


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s12()
    export_table(rows, values)
