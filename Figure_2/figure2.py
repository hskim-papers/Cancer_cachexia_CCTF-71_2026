"""Reproduce Figure 2.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 matplotlib==3.10.0 statsmodels==0.14.4 Pillow==11.1.0
Run:
    python figure2.py

Required inputs beside this script:
    figure2_expression.csv.gz: patient metadata and 71 log-expression columns.
    gene_categories.csv: gene and functional category.

TCGA expression is Xena Toil; CPTAC expression is log2(GDC STAR TPM + 1).
Final subtype labels are included. Blank labels mark reference-only tumors.
The script recalculates Mann-Whitney tests, BH q values and enriched-gene counts.

Output: Figure_2_output/ (SVG, PDF, 600-dpi PNG, gene tests and counts).
Data snapshot: 12 December 2026.
"""

from pathlib import Path


import argparse,json,hashlib,platform


import numpy as np


import pandas as pd


import matplotlib


import matplotlib.pyplot as plt


from matplotlib.colors import Normalize


from matplotlib.ticker import MaxNLocator


from PIL import Image


def configure(root,cfg):
    plt.style.use(STYLE)
    f=cfg['fonts']
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':f['family'],'font.size':f['base'],
        'figure.autolayout':False,'axes.grid':False,'axes.linewidth':.6,
        'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,'axes.spines.left':False,
        'xtick.direction':'in','ytick.direction':'in','pdf.fonttype':42,'ps.fonttype':42,
        'svg.fonttype':'none','svg.hashsalt':'figure2-cachexia','savefig.bbox':None,
        'figure.constrained_layout.w_pad':.04,'figure.constrained_layout.h_pad':.04,
        'figure.constrained_layout.hspace':.04,'figure.constrained_layout.wspace':.06})


def foreground(rgba):
    rgb=np.asarray(rgba[:3]);linear=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
    luminance=float(linear @ np.asarray([.2126,.7152,.0722]))
    black=(luminance+.05)/.05;white=1.05/(luminance+.05)
    return '#FFFFFF' if white>black else '#202020'


def matrix_for(counts,dataset,order,categories):
    return counts[counts.dataset.eq(dataset)].pivot(index='group',columns='category',values='n_enriched').reindex(index=order,columns=categories).to_numpy(dtype=float)


def draw_panel(ax,matrix,dataset,letter,groups,cfg,summary,norm,show_labels):
    f=cfg['fonts'];h=cfg['heatmap'];cats=cfg['categories'];nrow,ncol=matrix.shape
    if not np.isfinite(matrix).all():raise ValueError('Missing or non-finite heatmap cells')
    cmap=plt.get_cmap(h['colormap'])
    artist=ax.pcolormesh(np.arange(ncol+1),np.arange(nrow+1),matrix,
        cmap=cmap,norm=norm,shading='flat',edgecolors='none',rasterized=False,antialiased=False)
    ax.set_xlim(0,ncol);ax.set_ylim(nrow,0)
    lookup={c['code']:c for c in cfg['cancers']}
    labels=[lookup[g.split(':',1)[0]]['shared_label']+' '+g.split(':',1)[1] for g in groups]
    ax.set_yticks(np.arange(nrow)+.5,labels,fontsize=f['subtype'])
    ax.tick_params(axis='y',length=0,pad=5,labelleft=show_labels)
    if show_labels and h['color_row_labels']:
        for text,g in zip(ax.get_yticklabels(),groups):text.set_color(lookup[g.split(':',1)[0]]['color'])
    ax.set_xticks(np.arange(ncol)+.5,[c['label'] for c in cats],
        fontsize=f['category'],rotation=h['category_rotation_degrees'],ha='right',rotation_mode='anchor')
    ax.tick_params(axis='x',length=0,pad=6)
    cohort_n=int(summary[summary.dataset.eq(dataset)].n.sum())
    ax.set_title(f'{dataset} (n = {cohort_n:,})',fontsize=f['cohort_title'],fontweight='normal',pad=10)
    ax.text(0,1.018,letter,transform=ax.transAxes,fontsize=f['panel_letter'],fontweight='bold',va='bottom',ha='left')
    if h['show_numbers']:
        for i in range(nrow):
            for j in range(ncol):
                value=matrix[i,j]
                color=foreground(cmap(norm(value))) if h['number_color']=='auto' else h['number_color']
                ax.text(j+.5,i+.5,str(int(value)),ha='center',va='center',fontsize=f['number'],color=color)
    edge=0
    for cancer in cfg['cancers'][:-1]:
        edge+=len(cancer['subtypes'])
        ax.axhline(edge,color=h['cancer_separator_color'],linewidth=h['cancer_separator_width'])
    return artist


def add_colorbar(fig,cax,artist,cfg):
    cb=fig.colorbar(artist,cax=cax,orientation='horizontal')
    if cb.solids is not None:cb.solids.set_rasterized(False)
    cb.set_label('Number of positively enriched CCTF-71 genes',fontsize=cfg['fonts']['axis_label'],labelpad=5)
    cb.locator=MaxNLocator(nbins=5,integer=True);cb.update_ticks()
    cb.ax.tick_params(labelsize=cfg['fonts']['colorbar_tick'],direction='in',length=3,width=.6)
    cb.outline.set_linewidth(.6)


def polish_figure(fig, cfg, points=False):
    """Apply restrained typography while preserving numeric annotation text."""
    for ax in fig.axes:
        ax.title.set_fontweight('normal')
        ax.title.set_color('#111111')
        for item in ax.get_xticklabels() + ax.get_yticklabels():
            item.set_color('#111111')
        for spine in ax.spines.values():
            spine.set_color('#444444')
            spine.set_linewidth(.55)
        if points:
            for artist in ax.collections:
                if isinstance(artist, matplotlib.collections.PathCollection):
                    artist.set_facecolor(cfg['boxplot'].get('point_color', '#555555'))
                    artist.set_edgecolor('none')
                    artist.set_alpha(cfg['boxplot']['point_alpha'])
    for text in fig.texts:
        if text.get_text() not in ['A', 'B', 'C']:
            text.set_color('#111111')
            text.set_fontweight('normal')


def save(fig,out,name,cfg,records):
    polish_figure(fig, cfg)
    fig.canvas.draw();renderer=fig.canvas.get_renderer();outside=[];undisplayed_ticks=set()
    for ax in fig.axes:
        lo,hi=sorted(ax.get_xlim());undisplayed_ticks.update(t for t in ax.get_xticklabels() if not lo<=t.get_position()[0]<=hi)
        lo,hi=sorted(ax.get_ylim());undisplayed_ticks.update(t for t in ax.get_yticklabels() if not lo<=t.get_position()[1]<=hi)
    for text in fig.findobj(match=matplotlib.text.Text):
        if not text.get_visible() or not text.get_text().strip() or text in undisplayed_ticks:continue
        box=text.get_window_extent(renderer)
        if box.x0<-.5 or box.y0<-.5 or box.x1>fig.bbox.width+.5 or box.y1>fig.bbox.height+.5:outside.append(text.get_text())
    if outside:raise RuntimeError(f'{name}: text extends beyond canvas: {outside}')
    for ext in cfg['figure']['formats']:
        if ext=='tiff':continue
        kw={'facecolor':'white','bbox_inches':None}
        if ext=='png':kw['dpi']=cfg['figure']['dpi']
        if ext in ['pdf','svg']:kw['metadata']={'Title':name}
        fig.savefig(out/f'{name}.{ext}',**kw)
    if 'tiff' in cfg['figure']['formats']:
        path=out/f'{name}.png'
        if not path.exists():fig.savefig(path,dpi=cfg['figure']['dpi'],facecolor='white',bbox_inches=None)
        with Image.open(path) as im:im.convert('RGB').save(out/f'{name}.tiff',compression='tiff_lzw',dpi=(cfg['figure']['dpi'],)*2)
    fig.savefig(out/f'{name}_preview.png',dpi=cfg['figure']['preview_dpi'],facecolor='white',bbox_inches=None)
    records.append({'name':name,'size_inches':[float(x) for x in fig.get_size_inches()],
        'text_outside_canvas':outside,'min_visible_font_pt':min(t.get_fontsize() for t in fig.findobj(match=matplotlib.text.Text) if t.get_visible() and t.get_text().strip())})
    plt.close(fig)


def main():
    root=Path(__file__).resolve().parent;cfg=SETTINGS;out=OUTPUT_DIR
    out.mkdir(exist_ok=True);configure(root,cfg)
    counts, summary = calculate_counts(root, out)
    order=[c['code']+':'+s for c in cfg['cancers'] for s in c['subtypes']]
    categories=[c['key'] for c in cfg['categories']]
    matrices={ds:matrix_for(counts,ds,order,categories) for ds in ['TCGA','CPTAC']}
    maximum=max(float(x.max()) for x in matrices.values());minimum=min(float(x.min()) for x in matrices.values())
    vmax=maximum if cfg['heatmap']['vmax'] is None else float(cfg['heatmap']['vmax']);vmin=float(cfg['heatmap']['vmin'])
    if not(vmin<=minimum and vmax>=maximum and vmax>vmin):raise ValueError('Color limits must include all observed counts')
    norm=Normalize(vmin=vmin,vmax=vmax);s=cfg['figure'];records=[]
    fig=plt.figure(figsize=(s['width_in'],s['height_in']),layout='constrained')
    grid=fig.add_gridspec(2,2,height_ratios=[1,.025],hspace=.08,wspace=.10)
    axA=fig.add_subplot(grid[0,0]);axB=fig.add_subplot(grid[0,1],sharey=axA)
    for ax,ds,letter in [(axA,'TCGA','A'),(axB,'CPTAC','B')]:
        artist=draw_panel(ax,matrices[ds],ds,letter,order,cfg,summary,norm,show_labels=(ds=='TCGA'))
    add_colorbar(fig,fig.add_subplot(grid[1,:]),artist,cfg)
    save(fig,out,'Figure2',cfg,records)
    for ds,letter in [('TCGA','A'),('CPTAC','B')]:
        fig=plt.figure(figsize=(s['single_panel_width_in'],s['single_panel_height_in']),layout='constrained')
        grid=fig.add_gridspec(2,1,height_ratios=[1,.025],hspace=.08)
        artist=draw_panel(fig.add_subplot(grid[0]),matrices[ds],ds,letter,order,cfg,summary,norm,True)
        add_colorbar(fig,fig.add_subplot(grid[1]),artist,cfg)
        save(fig,out,f'Figure2{letter}',cfg,records)
    for ds in matrices:pd.DataFrame(matrices[ds].astype(int),index=order,columns=categories).rename_axis('subtype').to_csv(out/f'plotted_counts_{ds}.csv')
    metadata={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__,
        'configuration_sha256':hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest(),'color_limits':[vmin,vmax],'figures':records}
    (out/'render_metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Created Figure2 and separate TCGA/CPTAC panels in',out)


from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from cycler import cycler


# Figure settings.
SETTINGS = {'figure': {'width_in': 7.0,
            'height_in': 6.25,
            'single_panel_width_in': 4.5,
            'single_panel_height_in': 6.25,
            'dpi': 600,
            'preview_dpi': 180,
            'formats': ['svg', 'pdf', 'png']},
 'fonts': {'family': ['Arial', 'DejaVu Sans'],
           'base': 8.0,
           'subtype': 8.5,
           'category': 8.0,
           'number': 8.5,
           'axis_label': 9.0,
           'colorbar_tick': 8.0,
           'panel_letter': 12.0,
           'cohort_title': 9.0},
 'heatmap': {'colormap': 'Blues',
             'vmin': 0,
             'vmax': None,
             'show_numbers': True,
             'number_color': 'auto',
             'color_row_labels': False,
             'category_rotation_degrees': 45,
             'cancer_separator_color': '#AAAAAA',
             'cancer_separator_width': 0.5},
 'cancers': [{'code': 'COAD',
              'tcga_label': 'COAD',
              'cptac_label': 'Colon cancer',
              'cptac_project': 'CPTAC-2',
              'color': '#0072B2',
              'subtypes': ['CMS1', 'CMS2', 'CMS3', 'CMS4'],
              'shared_label': 'Colon'},
             {'code': 'HNSC',
              'tcga_label': 'HNSC',
              'cptac_label': 'HNSCC',
              'cptac_project': 'CPTAC-3',
              'color': '#009E73',
              'subtypes': ['Atypical', 'Basal', 'Classical', 'Mesenchymal'],
              'shared_label': 'Head/neck'},
             {'code': 'LUAD',
              'tcga_label': 'LUAD',
              'cptac_label': 'Lung adenocarcinoma',
              'cptac_project': 'CPTAC-3',
              'color': '#CC79A7',
              'subtypes': ['PI', 'PP', 'TRU'],
              'shared_label': 'Lung'},
             {'code': 'PAAD',
              'tcga_label': 'PAAD',
              'cptac_label': 'PDAC',
              'cptac_project': 'CPTAC-3',
              'color': '#E69F00',
              'subtypes': ['ADEX', 'Immunogenic', 'Progenitor', 'Squamous'],
              'shared_label': 'Pancreas'},
             {'code': 'STAD',
              'tcga_label': 'STAD',
              'cptac_label': 'Gastric cancer',
              'cptac_project': 'CPTAC-3',
              'color': '#607D8B',
              'subtypes': ['CIN', 'EBV', 'GS', 'MSI'],
              'shared_label': 'Gastric'}],
 'categories': [{'key': 'Chemokines (CXC+CC)', 'label': 'Chemokines'},
                {'key': 'IL & IL-6-family cytokines', 'label': 'IL / IL-6'},
                {'key': 'TNF/TNFR superfamily', 'label': 'TNF / TNFR'},
                {'key': 'TGF-β/BMP/activin superfamily', 'label': 'TGF-β / BMP'},
                {'key': 'CSF / IFN / other receptors', 'label': 'CSF / IFN'}]}

STYLE = {'axes.edgecolor': '#333333',
 'axes.facecolor': 'white',
 'axes.grid': True,
 'axes.labelpad': 4.0,
 'axes.labelsize': 9.0,
 'axes.labelweight': 'normal',
 'axes.linewidth': 0.8,
 'axes.prop_cycle': cycler('color', ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#F0E442', '#56B4E9', '#E69F00', '#000000']),
 'axes.spines.right': False,
 'axes.spines.top': False,
 'axes.titlesize': 10.0,
 'axes.titleweight': 'bold',
 'figure.autolayout': True,
 'figure.dpi': 300.0,
 'figure.edgecolor': 'white',
 'figure.facecolor': 'white',
 'figure.figsize': [3.5, 3.5],
 'font.family': ['sans-serif'],
 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
 'font.size': 9.0,
 'grid.alpha': 0.4,
 'grid.color': '#cccccc',
 'grid.linestyle': '-',
 'grid.linewidth': 0.5,
 'legend.borderpad': 0.3,
 'legend.fontsize': 8.0,
 'legend.frameon': False,
 'legend.handlelength': 1.5,
 'legend.loc': 'best',
 'lines.linewidth': 1.5,
 'lines.markeredgewidth': 0.5,
 'lines.markersize': 4.0,
 'savefig.bbox': 'tight',
 'savefig.dpi': 300.0,
 'savefig.format': 'pdf',
 'savefig.pad_inches': 0.05,
 'savefig.transparent': False,
 'scatter.edgecolors': 'face',
 'scatter.marker': 'o',
 'xtick.direction': 'out',
 'xtick.labelsize': 8.0,
 'xtick.major.size': 4.0,
 'xtick.major.width': 0.8,
 'xtick.minor.visible': False,
 'ytick.direction': 'out',
 'ytick.labelsize': 8.0,
 'ytick.major.size': 4.0,
 'ytick.major.width': 0.8,
 'ytick.minor.visible': False}

OUTPUT_DIR = Path(__file__).with_name("Figure_2_output")


def calculate_counts(root, out):
    expression = pd.read_csv(root / 'figure2_expression.csv.gz')
    categories = pd.read_csv(root / 'gene_categories.csv').set_index('gene').category
    genes = list(categories.index)
    missing = set(genes) - set(expression.columns)
    if missing:
        raise ValueError(f'Missing gene columns: {sorted(missing)}')
    classified = expression[expression.group.notna()]
    rows = []
    for (dataset, cancer), block in classified.groupby(['dataset', 'cohort']):
        for subtype in sorted(block.group.unique()):
            x = block.loc[block.group.eq(subtype), genes]
            y = block.loc[~block.group.eq(subtype), genes]
            p = mannwhitneyu(x, y, axis=0, alternative='two-sided', method='asymptotic').pvalue
            differences = x.median() - y.median()
            rows.extend(dict(dataset=dataset, cohort=cancer, group=subtype, gene=g,
                             category=categories[g], p=pv, delta_median=delta)
                        for g, pv, delta in zip(genes, p, differences))
    tests = pd.DataFrame(rows)
    # BH correction includes all subtype-by-gene tests within each cohort.
    tests['q'] = tests.groupby('dataset').p.transform(lambda p: multipletests(p, method='fdr_bh')[1])
    tests['enriched'] = (tests.p < .05) & (tests.q < .10) & (tests.delta_median > 0)
    tests.to_csv(out / 'gene_tests.csv', index=False)
    counts = tests.groupby(['dataset', 'cohort', 'group', 'category']).enriched.sum().rename('n_enriched').reset_index()
    counts.to_csv(out / 'gene_family_counts.csv', index=False)
    summary = classified.groupby(['dataset', 'group']).size().rename('n').reset_index()
    return counts, summary


if __name__ == "__main__":
    main()
