"""Reproduce Figure 1.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 matplotlib==3.10.0
Run:
    python figure1.py

Input: figure1_data.csv, placed beside this script.
Columns: dataset, cohort, patient, subtype, gsva.
Use a blank subtype for unclassified reference tumors.

The input contains the published patient-level CCTF-71 GSVA scores.
TCGA: Xena Toil expression, scored jointly across five cancer types.
CPTAC: GDC STAR TPM expression, scored separately by cancer type.
This script does not calculate GSVA from gene expression.
It recalculates z-scores, statistical tests, and Figure 1.

Output: Figure_1_output/Figure1.svg, Figure1.pdf, Figure1.png (600 dpi),
Kruskal_Wallis.csv, and Pairwise_Holm.csv.
Data snapshot: 12 December 2026.
"""

from pathlib import Path
import itertools

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

DATA_FILE = Path(__file__).with_name("figure1_data.csv")
OUTPUT_DIR = Path(__file__).with_name("Figure_1_output")

# Figure settings.
SETTINGS = {'figure': {'width_in': 7.0, 'height_in': 9.5, 'panel_A_height_fraction': 0.56, 'dpi': 600},
 'fonts': {'family': ['Arial', 'DejaVu Sans'],
           'base': 8.0,
           'axis_label': 9.0,
           'tick': 8.0,
           'subtype': 8.0,
           'panel_letter': 12.0,
           'panel_title': 9.0,
           'cohort_title': 9.0,
           'cancer_title': 8.0,
           'significance': 8.0},
 'boxplot': {'whisker_IQR': 1.5,
             'width': 0.58,
             'fill_alpha': 0.4,
             'median_linewidth': 0.85,
             'edge_linewidth': 0.55,
             'show_points': True,
             'point_size': 1.6,
             'point_alpha': 0.22,
             'jitter': 0.12,
             'point_color': '#555555'},
 'annotations': {'show_sample_sizes': True,
                 'show_pairwise_brackets': True,
                 'pairwise_alpha': 0.05,
                 'show_ns': False,
                 'bracket_linewidth': 0.45,
                 'bracket_spacing': 0.08},
 'random_seed': 42,
 'cancers': [{'code': 'COAD',
              'tcga_label': 'Colon',
              'cptac_label': 'Colon',
              'color': '#0072B2',
              'subtypes': ['CMS1', 'CMS2', 'CMS3', 'CMS4']},
             {'code': 'HNSC',
              'tcga_label': 'Head/neck',
              'cptac_label': 'Head/neck',
              'color': '#009E73',
              'subtypes': ['Atypical', 'Basal', 'Classical', 'Mesenchymal']},
             {'code': 'LUAD',
              'tcga_label': 'Lung',
              'cptac_label': 'Lung',
              'color': '#CC79A7',
              'subtypes': ['PI', 'PP', 'TRU']},
             {'code': 'PAAD',
              'tcga_label': 'Pancreas',
              'cptac_label': 'Pancreas',
              'color': '#E69F00',
              'subtypes': ['ADEX', 'Immunogenic', 'Progenitor', 'Squamous']},
             {'code': 'STAD',
              'tcga_label': 'Gastric',
              'cptac_label': 'Gastric',
              'color': '#607D8B',
              'subtypes': ['CIN', 'EBV', 'GS', 'MSI']}]}

PLOT_STYLE = {'axes.edgecolor': '#333333',
 'axes.facecolor': 'white',
 'axes.labelpad': 4.0,
 'axes.labelweight': 'normal',
 'axes.titlesize': 10.0,
 'axes.titleweight': 'bold',
 'figure.dpi': 300.0,
 'figure.edgecolor': 'white',
 'figure.facecolor': 'white',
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
 'savefig.dpi': 300.0,
 'savefig.format': 'pdf',
 'savefig.pad_inches': 0.05,
 'savefig.transparent': False,
 'scatter.edgecolors': 'face',
 'scatter.marker': 'o',
 'xtick.minor.visible': False,
 'ytick.direction': 'out',
 'ytick.major.width': 0.8,
 'ytick.minor.visible': False}

def load_data():
    """Calculate within-cancer z-scores using all reference tumors."""
    if not DATA_FILE.exists():
        raise FileNotFoundError("Place figure1_data.csv beside figure1.py.")
    reference = pd.read_csv(DATA_FILE)
    required = {"dataset", "cohort", "patient", "subtype", "gsva"}
    if not required.issubset(reference.columns):
        raise ValueError("Required columns: " + ", ".join(sorted(required)))
    assert reference.groupby("dataset").size().to_dict() == {"TCGA": 1911, "CPTAC": 747}
    assert not reference.duplicated(["dataset", "cohort", "patient"]).any()
    assert np.isfinite(reference["gsva"]).all()

    # Unclassified tumors contribute to the background mean and sample SD.
    reference["GSVA_z"] = reference.groupby(["dataset", "cohort"])["gsva"].transform(
        lambda values: (values - values.mean()) / values.std(ddof=1)
    )
    patients = reference.loc[reference["subtype"].notna()].copy()
    patients["group"] = patients["cohort"] + ":" + patients["subtype"]
    assert patients.groupby("dataset").size().to_dict() == {"TCGA": 1183, "CPTAC": 700}
    assert np.isfinite(patients["GSVA_z"]).all()
    return patients


# Statistical tests.
def holm_adjust(p_values):
    """Holm correction across every pair in one cancer/cohort panel."""
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    adjusted_sorted = np.maximum.accumulate((len(p_values) - np.arange(len(p_values))) * p_values[order])
    adjusted = np.empty(len(p_values))
    adjusted[order] = np.minimum(adjusted_sorted, 1.0)
    return adjusted


def calculate_statistics(patients):
    kw_rows, pair_rows = ([], [])
    for (dataset, cancer), block in patients.groupby(['dataset', 'cohort']):
        subtypes = sorted(block['subtype'].unique())
        arrays = [block.loc[block['subtype'] == s, 'gsva'].to_numpy() for s in subtypes]
        h_statistic, p_value = kruskal(*arrays)
        kw_rows.append({'dataset': dataset, 'cohort': cancer, 'n': len(block), 'H': h_statistic, 'p': p_value, 'epsilon_squared': h_statistic / (len(block) - 1)})
        panel_pairs = []
        for first, second in itertools.combinations(subtypes, 2):
            x = block.loc[block['subtype'] == first, 'gsva']
            y = block.loc[block['subtype'] == second, 'gsva']
            test = mannwhitneyu(x, y, alternative='two-sided', method='asymptotic', use_continuity=True)
            panel_pairs.append({'dataset': dataset, 'cohort': cancer, 'group1': cancer + ':' + first, 'group2': cancer + ':' + second, 'p': test.pvalue})
        adjusted = holm_adjust([row['p'] for row in panel_pairs])
        for row, value in zip(panel_pairs, adjusted):
            row['p_Holm'] = value
        pair_rows.extend(panel_pairs)
    return (pd.DataFrame(kw_rows), pd.DataFrame(pair_rows))


# Plotting.
def stars(p):
    if p < 0.0001:
        return '****'
    if p < 0.001:
        return '***'
    if p < 0.01:
        return '**'
    if p < 0.05:
        return '*'
    return 'ns'


def p_label(p):
    if p >= 0.001:
        return f'{p:.4f}'
    exponent = int(np.floor(np.log10(p)))
    mantissa = p / 10.0 ** exponent
    superscript = str(exponent).translate(str.maketrans('0123456789-', '⁰¹²³⁴⁵⁶⁷⁸⁹⁻'))
    return f'{mantissa:.1f} × 10{superscript}'


def configure(cfg):
    plt.style.use(PLOT_STYLE)
    f = cfg['fonts']
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': f['family'], 'font.size': f['base'], 'axes.labelsize': f['axis_label'], 'xtick.labelsize': f['tick'], 'ytick.labelsize': f['subtype'], 'axes.grid': False, 'axes.linewidth': 0.65, 'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'in', 'xtick.major.size': 2.5, 'xtick.major.width': 0.6, 'ytick.major.size': 0, 'figure.autolayout': False, 'savefig.bbox': None, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'svg.hashsalt': 'figure1-cachexia', 'figure.constrained_layout.w_pad': 0.025, 'figure.constrained_layout.h_pad': 0.025, 'figure.constrained_layout.hspace': 0.025, 'figure.constrained_layout.wspace': 0.04})
    np.random.seed(cfg['random_seed'])


def horizontal_boxes(ax, arrays, labels, colors, cfg, seed):
    spec = cfg['boxplot']
    rng = np.random.default_rng(seed)
    positions = np.arange(len(arrays)) + 1
    if spec['show_points']:
        for y, values, color in zip(positions, arrays, colors):
            ax.scatter(values, y + rng.uniform(-spec['jitter'], spec['jitter'], len(values)), s=spec['point_size'], color=color, alpha=spec['point_alpha'], linewidths=0, zorder=1)
    boxes = ax.boxplot(arrays, positions=positions, orientation='horizontal', widths=spec['width'], whis=spec['whisker_IQR'], patch_artist=True, showfliers=False, medianprops={'color': '#202020', 'linewidth': spec['median_linewidth']}, boxprops={'linewidth': spec['edge_linewidth'], 'edgecolor': '#555555'}, whiskerprops={'linewidth': spec['edge_linewidth'], 'color': '#555555'}, capprops={'linewidth': spec['edge_linewidth'], 'color': '#555555'})
    for patch, color in zip(boxes['boxes'], colors):
        patch.set_facecolor(color)
        patch.set_alpha(spec['fill_alpha'])
    ax.set_yticks(positions, labels, fontsize=cfg['fonts']['subtype'])
    ax.set_ylim(len(arrays) + 0.52, 0.48)
    ax.tick_params(axis='y', length=0, pad=4)
    ax.tick_params(axis='x', labelsize=cfg['fonts']['tick'])
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    ax.axvline(0, color='#999999', linestyle=':', linewidth=0.65, zorder=0)
    return positions


def assign_lanes(rows, subtypes):
    intervals = []
    for row in rows.itertuples(index=False):
        a = subtypes.index(row.group1.split(':', 1)[1]) + 1
        b = subtypes.index(row.group2.split(':', 1)[1]) + 1
        intervals.append((min(a, b), max(a, b), float(row.p_Holm)))
    intervals.sort(key=lambda x: (x[1] - x[0], x[0], x[1]))
    lanes = []
    assigned = []
    for a, b, p in intervals:
        lane = next((i for i, used in enumerate(lanes) if all((b < u or a > v for u, v in used))), len(lanes))
        if lane == len(lanes):
            lanes.append([])
        lanes[lane].append((a, b))
        assigned.append((a, b, p, lane))
    return (assigned, len(lanes))


def panel_A(parent, data, kw, pairs, cfg):
    fs = cfg['fonts']
    ann = cfg['annotations']
    cohort_figures = parent.subfigures(1, 2, wspace=0.035)
    for col, (ds, subfig) in enumerate(zip(['TCGA', 'CPTAC'], cohort_figures)):
        n = data[data.dataset.eq(ds)].shape[0]
        subfig.suptitle(f'{ds} (n = {n:,})', fontsize=fs['cohort_title'], fontweight='normal', x=0.64)
        axs = subfig.subplots(len(cfg['cancers']), 1, squeeze=False).ravel()
        for ax, cancer in zip(axs, cfg['cancers']):
            code = cancer['code']
            subtypes = cancer['subtypes']
            block = data[data.dataset.eq(ds) & data.cohort.eq(code)]
            arrays = [block[block.subtype.eq(s)].sort_values('patient').gsva.to_numpy() for s in subtypes]
            labels = [s + (f' (n = {len(v)})' if ann['show_sample_sizes'] else '') for s, v in zip(subtypes, arrays)]
            horizontal_boxes(ax, arrays, labels, [cancer['color']] * len(arrays), cfg, cfg['random_seed'])
            test = kw.loc[kw.dataset.eq(ds) & kw.cohort.eq(code)].iloc[0]
            value = float(test['p'])
            epsilon = float(test['H']) / (int(test['n']) - 1)
            display = cancer['tcga_label'] if ds == 'TCGA' else cancer['cptac_label']
            ax.set_title(f'{display}\nKW P = ' + p_label(value) + f'; ε² = {epsilon:.3f}', loc='left', fontsize=fs['cancer_title'], fontfamily='DejaVu Sans', fontweight='normal', color='#202020', pad=3)
            lo = min((float(v.min()) for v in arrays))
            hi = max((float(v.max()) for v in arrays))
            span = max(hi - lo, 0.2)
            selected = pairs[pairs.dataset.eq(ds) & pairs.cohort.eq(code)].copy()
            if not ann['show_ns']:
                selected = selected[selected.p_Holm.lt(ann['pairwise_alpha'])]
            assigned, n_lanes = assign_lanes(selected, subtypes) if ann['show_pairwise_brackets'] else ([], 0)
            for a, b, p, lane in assigned:
                x = hi + span * (0.065 + ann['bracket_spacing'] * lane)
                tip = span * 0.018
                ax.plot([x - tip, x, x, x - tip], [a, a, b, b], color='#333333', linewidth=ann['bracket_linewidth'], clip_on=False)
                ax.text(x + span * 0.012, (a + b) / 2, stars(p), rotation=90, ha='left', va='center', fontsize=fs['significance'], clip_on=False)
            right = hi + span * (0.04 if not n_lanes else 0.065 + ann['bracket_spacing'] * (n_lanes - 1) + 0.12)
            ax.set_xlim(lo - span * 0.04, right)
        axs[-1].set_xlabel('CCTF-71 GSVA score', fontsize=fs['axis_label'])
    parent.text(0.008, 0.997, 'A', transform=parent.transSubfigure, fontsize=fs['panel_letter'], fontweight='bold', va='top')


def score_axis(ax, data, order, field, cfg, show_labels):
    lookup = {c['code']: c for c in cfg['cancers']}
    arrays = [data[data.group.eq(g)].sort_values('patient')[field].to_numpy() for g in order]
    labels = [g.replace(':', ' ') + (f' (n = {len(v)})' if cfg['annotations']['show_sample_sizes'] else '') for g, v in zip(order, arrays)]
    horizontal_boxes(ax, arrays, labels, [lookup[g.split(':')[0]]['color'] for g in order], cfg, cfg['random_seed'])
    if show_labels:
        for label, g in zip(ax.get_yticklabels(), order):
            label.set_color('#111111')
    else:
        ax.tick_params(axis='y', labelleft=False)
    values = np.concatenate(arrays)
    span = max(float(values.max() - values.min()), 0.1)
    ax.set_xlim(values.min() - span * 0.06, values.max() + span * 0.06)
    ax.set_xlabel('GSVA score' if field == 'gsva' else 'Within-cancer GSVA z-score', fontsize=cfg['fonts']['axis_label'])


def panel_BC(parent, data, order, cfg):
    axs = parent.subplots(1, 2, sharey=True, gridspec_kw={'wspace': 0.08})
    for ax, field, letter, title in zip(axs, ['gsva', 'GSVA_z'], ['B', 'C'], ['Original CCTF-71 GSVA score', 'Within-cancer z-score']):
        score_axis(ax, data, order, field, cfg, show_labels=letter == 'B')
        ax.set_title(title, fontsize=cfg['fonts']['panel_title'], fontweight='normal', pad=9)
        ax.text(-0.035, 1.052, letter, transform=ax.transAxes, fontsize=cfg['fonts']['panel_letter'], fontweight='bold', va='bottom')
    return axs


def polish_figure(fig, cfg, points=False):
    """Apply restrained typography while preserving numeric annotation text."""
    for ax in fig.axes:
        ax.title.set_fontweight('normal')
        ax.title.set_color('#111111')
        for item in ax.get_xticklabels() + ax.get_yticklabels():
            item.set_color('#111111')
        for spine in ax.spines.values():
            spine.set_color('#444444')
            spine.set_linewidth(0.55)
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


# Run and save.
def main():
    patients = load_data()
    kw, pairs = calculate_statistics(patients)
    tcga = patients.loc[patients['dataset'] == 'TCGA'].copy()
    medians = tcga.groupby('group')['gsva'].median().rename('median').reset_index()
    order = medians.sort_values(['median', 'group'], ascending=[False, True])['group'].tolist()
    assert len(order) == 19
    assert len(kw) == 10 and len(pairs) == 54
    configure(SETTINGS)
    size = SETTINGS['figure']
    figure = plt.figure(figsize=(size['width_in'], size['height_in']), layout='constrained')
    upper, lower = figure.subfigures(2, 1, height_ratios=[size['panel_A_height_fraction'], 1 - size['panel_A_height_fraction']], hspace=0.025)
    panel_A(upper, patients, kw, pairs, SETTINGS)
    panel_BC(lower, tcga, order, SETTINGS)
    polish_figure(figure, SETTINGS, points=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for extension in ['svg', 'pdf', 'png']:
        figure.savefig(OUTPUT_DIR / ('Figure1.' + extension), dpi=size['dpi'], facecolor='white', bbox_inches=None)
    plt.close(figure)
    kw.to_csv(OUTPUT_DIR / 'Kruskal_Wallis.csv', index=False)
    pairs.to_csv(OUTPUT_DIR / 'Pairwise_Holm.csv', index=False)
    print('Figure 1 created:', OUTPUT_DIR)
    print('Classified tumors: TCGA 1,183; CPTAC 700. KW tests: 10; pairwise tests: 54.')


if __name__ == "__main__":
    main()
