"""Reproduce Figure 5.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 matplotlib==3.10.0 statsmodels==0.14.4 Pillow==11.1.0
Run:
    python figure5.py

Required inputs beside this script:
    figure5_profiles.csv: dataset, group, and 70 gene columns.

Each profile is the subtype median of patient-level gene z-scores.
Genes were standardized within each cancer type and cohort using all reference tumors.
This script recalculates Spearman correlations across the 70 genes.

Output: Figure_5_output/ (SVG, PDF, 600-dpi PNG and both correlation matrices).
Data snapshot: 12 December 2026.
"""

from pathlib import Path


import argparse,itertools,json


import numpy as np


import pandas as pd


from scipy.stats import spearmanr


import matplotlib


import matplotlib.pyplot as plt


from matplotlib.patches import Rectangle


def main():
    root=Path(__file__).resolve().parent
    out=root/'Figure_5_output';out.mkdir(exist_ok=True)
    selected=SELECTED_GROUPS
    profiles=pd.read_csv(root/'figure5_profiles.csv')
    matrices={}
    for cohort in ['TCGA','CPTAC']:
        values=profiles.loc[profiles.dataset.eq(cohort)].set_index('group').drop(columns='dataset')
        if values.shape != (19,70) or not np.isfinite(values.to_numpy()).all():
            raise ValueError('Each cohort requires 19 subtypes and 70 finite gene values')
        matrices[cohort]=values.T.corr(method='spearman')
    order=selected['G1']+selected['G2']+[k for k in matrices['TCGA'].index if k not in selected['G1']+selected['G2']]
    organ={'COAD':'Colon','HNSC':'Head/neck','LUAD':'Lung','PAAD':'Pancreas','STAD':'Gastric'}
    labels=[organ[k.split(':')[0]]+' '+k.split(':')[1]for k in order]
    plt.rcParams.update({'font.family':['Arial','DejaVu Sans'],'font.size':8,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.5,'savefig.facecolor':'white'})
    fig=plt.figure(figsize=(7.25,4.6))
    # Fixed square axes leave enough room for all subtype labels at the final print width.
    side=2.27;bottom=1.72
    axes=[fig.add_axes([left/7.25,bottom/4.6,side/7.25,side/4.6])for left in [1.25,4.94]]
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#F0F0F0')
    for ax,(cohort,m) in zip(axes,matrices.items()):
        values=m.loc[order,order].values.copy()
        # Draw each cell as a vector shape in SVG and PDF.
        edges=np.arange(len(order)+1)-.5
        im=ax.pcolormesh(edges,edges,values,vmin=-1,vmax=1,cmap=cmap,
                         shading='flat',edgecolors='none',antialiased=False,rasterized=False)
        ax.set_xlim(-.5,len(order)-.5)
        ax.set_ylim(len(order)-.5,-.5)
        ax.set_aspect('equal')
        ax.set_xticks(range(len(order)),labels,rotation=65,ha='right',rotation_mode='anchor',fontsize=7)
        ax.set_yticks(range(len(order)),labels,fontsize=7)
        ax.tick_params(length=0,pad=2)
        for spine in ax.spines.values():spine.set_visible(False)
        start=0
        for name,color,style in [('G1','#0072B2','solid'),('G2','#D55E00','solid')]:
            n=len(selected[name]);ax.add_patch(Rectangle((start-.5,start-.5),n,n,fill=False,edgecolor=color,lw=1.5,linestyle=style))
            start+=n
        ax.set_title(cohort,fontsize=10,pad=7)
        ax.text(-.52,1.04,'A' if cohort=='TCGA' else 'B',transform=ax.transAxes,fontsize=13,fontweight='bold',va='bottom')
        display=m.loc[order,order].copy();display.index=labels;display.columns=labels
        display.to_csv(out/f'Figure5_matrix_{cohort}.csv')
    cax=fig.add_axes([.28,.075,.5,.024])
    cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-1,-.5,0,.5,1])
    # Keep the color bar vector-based as well.
    cb.solids.set_rasterized(False)
    cb.ax.tick_params(labelsize=8,length=2,pad=2);cb.outline.set_linewidth(.5)
    cb.set_label('Spearman ρ',fontsize=9,labelpad=3)
    for ext in ['pdf','svg','png']:
        fig.savefig(out/f'Figure5.{ext}',dpi=600)
    fig.savefig(out/'Figure5_preview.png',dpi=190)
    plt.close(fig)
    print('Created Figure5 and both correlation matrices in', out)


SELECTED_GROUPS = {'G1': ['COAD:CMS1', 'LUAD:PI', 'STAD:EBV', 'STAD:MSI'],
 'G2': ['HNSC:Classical', 'LUAD:PP', 'STAD:CIN']}

if __name__ == "__main__":
    main()
