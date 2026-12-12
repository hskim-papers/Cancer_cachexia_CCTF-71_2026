"""Reproduce Figure 3.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 matplotlib==3.10.0 statsmodels==0.14.4 Pillow==11.1.0
Run:
    python figure3.py

Required inputs beside this script:
    figure3_data.csv.gz: one row per patient and cell type.
    Required columns: dataset, cohort, patient, id, subtype, group, axis,
    theta_final (RNA fraction), updated_count (CCTF posterior count).

The counts were estimated using updated BayesPrism references and 62 common CCTF genes.
This script does not rerun BayesPrism. It recalculates patient contributions,
subtype means, Kruskal-Wallis tests and epsilon-squared.

Output: Figure_3_output/ (SVG, PDF, 600-dpi PNG and plotted numerical summaries).
Data snapshot: 12 December 2026.
"""

from pathlib import Path


import argparse


import hashlib


import json


import platform


import numpy as np


import pandas as pd


import matplotlib


import matplotlib.pyplot as plt


from matplotlib.colors import Normalize


from matplotlib.patches import Patch, Rectangle


from PIL import Image


def configure(root, cfg):
    plt.style.use(STYLE)
    fonts = cfg['fonts']
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': fonts['family'],
        'font.size': fonts['base'], 'figure.autolayout': False,
        'axes.grid': False, 'axes.linewidth': .6,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.spines.bottom': False, 'axes.spines.left': False,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'svg.hashsalt': 'figure3-cachexia', 'savefig.bbox': None,
        'xtick.direction': 'out', 'ytick.direction': 'out'})


def stars(p):
    if not np.isfinite(p) or not 0 <= p <= 1:
        raise ValueError('Invalid Kruskal-Wallis P value')
    if p < .001:
        return '***'
    if p < .01:
        return '**'
    if p < .05:
        return '*'
    return 'ns'


def foreground(rgba):
    rgb = np.asarray(rgba[:3])
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
    luminance = float(linear @ np.asarray([.2126, .7152, .0722]))
    return '#FFFFFF' if 1.05 / (luminance + .05) > (luminance + .05) / .05 else '#111111'


def groups(cfg):
    return [c['code'] + ':' + s for c in cfg['cancers'] for s in c['subtypes']]


def matrix(means, dataset, order, axes, field):
    values = means.loc[means.dataset.eq(dataset)].pivot(index='group', columns='axis', values=field)
    result = values.reindex(index=order, columns=axes).to_numpy(dtype=float)
    if not np.isfinite(result).all():
        raise ValueError('Missing or non-finite mean values')
    return result


def axes_inches(fig, rect):
    width, height = fig.get_size_inches()
    x, y, w, h = rect
    return fig.add_axes([x / width, y / height, w / width, h / height])


def text_inches(fig, x, y, text, **kwargs):
    width, height = fig.get_size_inches()
    return fig.text(x / width, y / height, text, **kwargs)


def panel_heading(fig, cfg, offset, height, letter, title):
    f = cfg['fonts']
    text_inches(fig, .08, offset + height - .12, letter,
                fontsize=f['panel_letter'], fontweight='bold', va='top')
    text_inches(fig, .34, offset + height - .14, title,
                fontsize=f['panel_title'], fontweight='bold', va='top')


def draw_a(fig, offset, height, cfg, means, counts):
    """Keep subtype order and values; align cohort columns with panel B."""
    f = cfg['fonts']
    layout = cfg['layout']
    scale = float(fig.get_size_inches()[0]) / layout['reference_width_in']
    panel_heading(fig, cfg, offset, height, 'A', 'Estimated RNA fractions')
    types = cfg['cell_types']
    order = groups(cfg)
    keys = [c['key'] for c in types]
    handles = [Patch(facecolor=c['color'], edgecolor='none', label=c['label']) for c in types]
    fig.legend(handles=handles, ncol=len(handles), frameon=False, loc='upper center',
        bbox_to_anchor=(.5, (offset + height - .38) / fig.get_size_inches()[1]), fontsize=f['legend'],
        handlelength=1, handletextpad=.35, columnspacing=.85, borderaxespad=0)
    axes = []
    for dataset, x in [('TCGA', layout['left_column_x_in']), ('CPTAC', layout['right_column_x_in'])]:
        values = matrix(means, dataset, order, keys, 'theta_final') * 100
        n = counts.loc[dataset].reindex(order)
        ax = axes_inches(fig, (x * scale, offset + .50, layout['column_width_in'] * scale, height - 1.43))
        axes.append(ax)
        cumulative = np.zeros(len(order))
        for j, cell in enumerate(types):
            ax.barh(np.arange(len(order)), values[:, j], left=cumulative, height=cfg['bars']['height'],
                    color=cell['color'], edgecolor='none')
            cumulative += values[:, j]
        labels = [g.split(':')[1] + (f' (n={int(nn)})' if cfg['bars']['show_sample_sizes'] else '') for g, nn in zip(order, n)] if dataset == 'TCGA' else [f'n={int(nn)}' if cfg['bars']['show_sample_sizes'] else '' for nn in n]
        ax.set_yticks(np.arange(len(order)), labels, fontsize=f['subtype'])
        ax.tick_params(axis='y', length=0, pad=4)
        ax.set_ylim(len(order) - .5, -.5)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.tick_params(axis='x', labelsize=f['base'], length=2.5, width=.55, pad=2)
        ax.set_xlabel('RNA fraction (%)', fontsize=f['axis_label'], labelpad=3)
        ax.set_title(f'{dataset} (n = {int(n.sum()):,})', fontsize=f['cohort_title'], fontweight='normal', pad=7)
        edge = -.5
        for cancer in cfg['cancers'][:-1]:
            edge += len(cancer['subtypes'])
            ax.axhline(edge, color=cfg['bars']['separator_color'], linewidth=cfg['bars']['separator_width'])
    start = 0
    for cancer in cfg['cancers']:
        center = start + (len(cancer['subtypes']) - 1) / 2
        py = fig.transFigure.inverted().transform(axes[0].transData.transform((0, center)))[1]
        fig.text(layout['cancer_label_x_in'] * scale / fig.get_size_inches()[0], py, cancer['shared_label'], rotation=90,
                 fontsize=f['cancer_label'], ha='center', va='center', color='#111111')
        start += len(cancer['subtypes'])


def percent_label(value, cfg):
    if 0 < value < .1:
        return cfg['heatmap']['small_positive_label']
    return f"{value:.{cfg['heatmap']['decimals']}f}"


def draw_b(fig, offset, height, cfg, means, kw):
    width = float(fig.get_size_inches()[0])
    layout = cfg['layout']
    scale = width / layout['reference_width_in']
    column_width = layout['column_width_in']
    f = cfg['fonts']
    cell_types = cfg['cell_types']
    keys = [c['key'] for c in cell_types]
    h = cfg['heatmap']
    norm = Normalize(vmin=h['vmin'], vmax=h['vmax'])
    cmap = plt.get_cmap(h['colormap'])
    if h['vmin'] != 0 or h['vmax'] != 100:
        raise ValueError('Contribution heatmaps must retain the interpretable 0-100% color scale')
    panel_heading(fig, cfg, offset, height, 'B', 'CCTF RNA contributions by cell type')
    for ds, x in [('TCGA', layout['left_column_x_in']), ('CPTAC', layout['right_column_x_in'])]:
        text_inches(fig, (x + column_width / 2) * scale, offset + height - .42, ds,
                    fontsize=f['cohort_title'], fontweight='bold', ha='center', va='top')
        for j, cell in enumerate(cell_types):
            text_inches(fig, (x + (j + .5) * column_width / len(keys)) * scale, offset + height - .67, cell['header'],
                        fontsize=f['cell_header'], ha='center', va='center', linespacing=1.0)
    row_count = sum(len(c['subtypes']) + 2 for c in cfg['cancers'])
    top = offset + height - .85
    bottom = offset + .50
    gap = h['block_gap_in']
    row_height = (top - bottom - gap * (len(cfg['cancers']) - 1)) / row_count
    if row_height * 72 < f['number'] * 1.12:
        raise ValueError('Panel B rows are too short for the requested font size; increase panel_b_height_in')
    cursor = top
    for cancer in cfg['cancers']:
        order = [cancer['code'] + ':' + s for s in cancer['subtypes']]
        nrows = len(order) + 2
        block_height = nrows * row_height
        text_inches(fig, layout['cancer_label_x_in'] * scale, cursor - block_height / 2, cancer['shared_label'],
                    fontsize=f['axis_label'], fontweight='bold', rotation=90, ha='center', va='center')
        for dataset, x in [('TCGA', layout['left_column_x_in']), ('CPTAC', layout['right_column_x_in'])]:
            ax = axes_inches(fig, (x * scale, cursor - block_height, column_width * scale, block_height))
            values = matrix(means, dataset, order, keys, 'share_pct')
            if values.min() < 0 or values.max() > 100:
                raise ValueError('Contributions must be in [0,100]')
            artist = ax.pcolormesh(np.arange(len(keys) + 1), np.arange(len(order) + 1), values,
                                  shading='flat', cmap=cmap, norm=norm, edgecolors='none',
                                  rasterized=False, antialiased=False)
            ax.add_patch(Rectangle((0, len(order)), len(keys), 2,
                                   facecolor=h['p_row_color'], edgecolor='none'))
            ax.axhline(len(order), color='#BBBBBB', linewidth=.5)
            if h['show_numbers']:
                for i in range(len(order)):
                    for j in range(len(keys)):
                        ax.text(j + .5, i + .5, percent_label(values[i, j], cfg),
                                ha='center', va='center', fontsize=f['number'],
                                color=foreground(cmap(norm(values[i, j]))))
            tests = kw.loc[kw.dataset.eq(dataset) & kw.cohort.eq(cancer['code'])].set_index('axis').reindex(keys)
            pvalues = tests.p
            effects = tests.H/(tests.n-1)
            if not np.allclose(effects, tests.epsilon_squared, rtol=1e-12):
                raise ValueError('Effect sizes do not match H/(n-1)')
            for j, value in enumerate(effects):
                ax.text(j+.5, len(order)+1.5, f'{value:.3f}', ha='center', va='center',
                        fontsize=f['number'], color='#111111')
            for j, p in enumerate(pvalues):
                ax.text(j + .5, len(order) + .5, stars(p), ha='center', va='center',
                        fontsize=f['number'], color='#111111')
            ax.set_yticks(np.arange(nrows) + .5, cancer['subtypes'] + ['KW P', 'ε²'], fontsize=f['subtype'])
            ax.tick_params(axis='y', length=0, pad=4)
            ax.set_xticks([])
            ax.set_xlim(0, len(keys))
            ax.set_ylim(nrows, 0)
        cursor -= block_height + gap
    cax = axes_inches(fig, (2.01 * scale, offset + .31, 4.2 * scale, .10))
    cb = fig.colorbar(artist, cax=cax, orientation='horizontal', ticks=[0, 25, 50, 75, 100])
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
    cb.ax.tick_params(labelsize=f['base'], length=2, width=.5, pad=1)
    cb.set_label('Mean contribution to modeled CCTF RNA (%)', fontsize=f['axis_label'], labelpad=2)
    cb.outline.set_linewidth(.5)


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


def save(fig, output, name, cfg, records):
    polish_figure(fig, cfg)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    outside, fonts = [], []
    hidden_ticks = set()
    for ax in fig.axes:
        lo, hi = sorted(ax.get_xlim())
        hidden_ticks.update(t for t in ax.get_xticklabels() if not lo <= t.get_position()[0] <= hi)
        lo, hi = sorted(ax.get_ylim())
        hidden_ticks.update(t for t in ax.get_yticklabels() if not lo <= t.get_position()[1] <= hi)
    for item in fig.findobj(match=matplotlib.text.Text):
        if not item.get_visible() or not item.get_text().strip() or item in hidden_ticks:
            continue
        fonts.append(float(item.get_fontsize()))
        box = item.get_window_extent(renderer)
        if box.x0 < -.5 or box.y0 < -.5 or box.x1 > fig.bbox.width + .5 or box.y1 > fig.bbox.height + .5:
            outside.append(item.get_text())
    if outside:
        raise RuntimeError(f'{name}: text outside canvas: {outside}')
    for extension in cfg['figure']['formats']:
        if extension == 'tiff':
            continue
        options = {'facecolor': 'white', 'bbox_inches': None}
        if extension == 'png':
            options['dpi'] = cfg['figure']['dpi']
        if extension in ['pdf', 'svg']:
            options['metadata'] = {'Title': name}
        fig.savefig(output / f'{name}.{extension}', **options)
    if 'tiff' in cfg['figure']['formats']:
        png = output / f'{name}.png'
        if not png.exists():
            fig.savefig(png, dpi=cfg['figure']['dpi'], facecolor='white', bbox_inches=None)
        with Image.open(png) as im:
            im.convert('RGB').save(output / f'{name}.tiff', compression='tiff_lzw', dpi=(cfg['figure']['dpi'],) * 2)
    fig.savefig(output / f'{name}_preview.png', dpi=cfg['figure']['preview_dpi'], facecolor='white', bbox_inches=None)
    records.append({'name': name, 'size_inches': [float(x) for x in fig.get_size_inches()],
                    'min_visible_font_pt': min(fonts), 'text_outside_canvas': outside})
    plt.close(fig)


def main():
    root = Path(__file__).resolve().parent
    cfg = SETTINGS
    output = OUTPUT_DIR
    output.mkdir(parents=True, exist_ok=True)
    configure(root, cfg)
    patients, means, kw = calculate_summaries(root)
    counts = patients.drop_duplicates(['dataset', 'cohort', 'patient']).groupby(['dataset', 'group']).size()
    size = cfg['figure']
    if abs(size['height_in'] - size['panel_a_height_in'] - size['panel_b_height_in']) > 1e-8:
        raise ValueError('height_in must equal panel_a_height_in + panel_b_height_in')
    records = []
    fig = plt.figure(figsize=(size['width_in'], size['height_in']))
    draw_a(fig, size['panel_b_height_in'], size['panel_a_height_in'], cfg, means, counts)
    draw_b(fig, 0, size['panel_b_height_in'], cfg, means, kw)
    save(fig, output, 'Figure3', cfg, records)
    for letter, height, draw in [('A', size['panel_a_height_in'], draw_a), ('B', size['panel_b_height_in'], draw_b)]:
        fig = plt.figure(figsize=(size['width_in'], height))
        draw(fig, 0, height, cfg, means, counts if letter == 'A' else kw)
        save(fig, output, 'Figure3' + letter, cfg, records)
    plotted = means.copy()
    plotted['final_RNA_fraction_pct'] = plotted.theta_final * 100
    plotted = plotted.rename(columns={'share_pct': 'CCTF_RNA_contribution_pct'}).drop(columns='theta_final')
    plotted.to_csv(output / 'plotted_subtype_means.csv', index=False, float_format='%.17g')
    tests = kw.copy()
    tests['display_symbol'] = tests.p.map(stars)
    tests['display_epsilon_squared'] = tests.epsilon_squared.map(lambda v: f'{v:.3f}')
    tests.to_csv(output / 'plotted_KW_tests.csv', index=False, float_format='%.17g')
    counts.rename('n').reset_index().to_csv(output / 'plotted_sample_sizes.csv', index=False)
    metadata = {'python': platform.python_version(), 'numpy': np.__version__, 'pandas': pd.__version__,
                'matplotlib': matplotlib.__version__, 'configuration_sha256': hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest(),
                'source_analysis': 'All_cells_reference_20261202', 'common_CCTF_genes': 62,
                'panel_A_field': 'theta_final * 100', 'panel_B_field': 'share_pct',
                'KW_adjustment': 'none', 'effect_size_formula': 'rank epsilon-squared = H/(n-1)', 'figures': records}
    (output / 'render_metadata.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Created Figure3, Figure3A, and Figure3B in', output)


from scipy.stats import kruskal
from cycler import cycler


# Figure settings.
SETTINGS = {'figure': {'width_in': 7.0,
            'height_in': 9.7,
            'panel_a_height_in': 4.0,
            'panel_b_height_in': 5.7,
            'dpi': 600,
            'preview_dpi': 180,
            'formats': ['svg', 'pdf', 'png']},
 'fonts': {'family': ['Arial', 'DejaVu Sans'],
           'base': 8.0,
           'subtype': 8.0,
           'number': 8.2,
           'cell_header': 8.0,
           'legend': 8.0,
           'axis_label': 8.5,
           'cohort_title': 9.0,
           'panel_title': 9.0,
           'panel_letter': 12.0,
           'cancer_label': 8.0},
 'bars': {'height': 0.74,
          'separator_color': '#BBBBBB',
          'separator_width': 0.45,
          'show_sample_sizes': True},
 'heatmap': {'colormap': 'Blues',
             'vmin': 0.0,
             'vmax': 100.0,
             'show_numbers': True,
             'decimals': 1,
             'small_positive_label': '<0.1',
             'p_row_color': '#F4F4F4',
             'block_gap_in': 0.15},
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
 'cell_types': [{'key': 'malignant',
                 'label': 'Tumor epithelial',
                 'header': 'Tumor\nepith.',
                 'color': '#0072B2'},
                {'key': 'CAF',
                 'label': 'Fibroblasts',
                 'header': 'Fibro-\nblasts',
                 'color': '#E69F00'},
                {'key': 'myeloid',
                 'label': 'Myeloid',
                 'header': 'Myeloid',
                 'color': '#009E73'},
                {'key': 'TNK', 'label': 'T/NK', 'header': 'T/NK', 'color': '#CC79A7'},
                {'key': 'Bcell', 'label': 'B cell', 'header': 'B cell', 'color': '#56B4E9'},
                {'key': 'endo',
                 'label': 'Endothelial',
                 'header': 'Endoth.',
                 'color': '#D55E00'}],
 'layout': {'reference_width_in': 7.0,
            'left_column_x_in': 1.45,
            'right_column_x_in': 4.68,
            'column_width_in': 2.17,
            'cancer_label_x_in': 0.12}}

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

OUTPUT_DIR = Path(__file__).with_name("Figure_3_output")


def calculate_summaries(root):
    patients = pd.read_csv(root / 'figure3_data.csv.gz')
    if patients.duplicated(['id', 'axis']).any():
        raise ValueError('Duplicate patient-cell-type rows')
    totals = patients.groupby('id').updated_count.transform('sum')
    if (totals <= 0).any():
        raise ValueError('Each patient must have positive modeled CCTF counts')
    patients['share_pct'] = 100 * patients.updated_count / totals
    if not np.allclose(patients.groupby('id').theta_final.sum(), 1):
        raise ValueError('Final RNA fractions must sum to one')
    means = patients.groupby(['dataset','cohort','subtype','group','axis'])[['theta_final','share_pct']].mean().reset_index()
    rows = []
    for (dataset, cancer, cell_type), block in patients.groupby(['dataset','cohort','axis']):
        h, p = kruskal(*[d.share_pct for _, d in block.groupby('subtype')])
        rows.append(dict(dataset=dataset, cohort=cancer, axis=cell_type, n=len(block),
                         H=h, p=p, epsilon_squared=h/(len(block)-1)))
    return patients, means, pd.DataFrame(rows)


if __name__ == "__main__":
    main()
