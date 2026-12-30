"""Figures 2 to 6 of the manuscript, drawn from data/ and from the tables that the analysis scripts write to outputs/.

Run it after the other scripts:
    python scripts/11_agua_final.py
    python scripts/12_pca_corr.py
    python scripts/20_solo.py
    python scripts/30_guildas.py
    python scripts/40_figuras.py
It writes outputs/figures/Figure_2.pdf to Figure_6.pdf: vector files, 186 mm wide, with the font embedded
(Liberation Sans, or Arial where that is installed). Figure 1 (study area map) was made in a GIS and is not drawn here.
"""
import matplotlib
matplotlib.use('Agg')

import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patheffects
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

MM = 1 / 25.4
FULL_W = 186 * MM          # under the journal's 190 mm page width once the tight bounding box is added
C1_COLOR, C2_COLOR = '#B8860B', '#1F6E8C'
C1_FILL, C2_FILL = '#E2CD9C', '#ACCCD8'
SOIL_COLOR = '#3A7D44'
CAMP = {'C1': ('Less rainy (Jul 2022)', C1_COLOR, C1_FILL), 'C2': ('Rainy (Apr 2023)', C2_COLOR, C2_FILL)}
STATION = {'M': ('Upstream (U)', '^', '--'), 'J': ('Downstream (D)', 'o', '-')}
ISLANDS = [('P3', 'Angapijó'), ('P4', 'Conceição'), ('P1', 'Santana'), ('P2', 'Santaninha'), ('P5', 'São Joaquim'), ('P6', 'Tauaré')]
EDGE = '#262626'
UMOL = r'µmol L$^{-1}$'


def set_style():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic',
        'mathtext.bf': 'Liberation Sans:bold', 'mathtext.default': 'regular',
        'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.titlelocation': 'left', 'axes.titleweight': 'normal',
        'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
        'xtick.direction': 'out', 'ytick.direction': 'out', 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.width': 0.5, 'ytick.minor.width': 0.5,
        'legend.frameon': False, 'lines.linewidth': 1.0, 'patch.linewidth': 0.5,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
    })


def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='left')


def swarm(values, width, nbins=12, step=0.05):
    """Deterministic, evenly spread x offsets: points in the same value bin are set side by side."""
    v = np.asarray(values, float)
    off = np.zeros(len(v))
    if len(v) < 2 or np.ptp(v) == 0:
        return off
    edges = np.linspace(v.min(), v.max(), nbins + 1)
    idx = np.clip(np.digitize(v, edges[1:-1]), 0, nbins - 1)
    for b in np.unique(idx):
        members = np.where(idx == b)[0]
        members = members[np.argsort(v[members])]
        k = len(members)
        s = min(step, width / max(k - 1, 1))
        off[members] = (np.arange(k) - (k - 1) / 2) * s
    return off


def load_water(repo):
    return pd.read_csv(Path(repo) / 'data' / '01_water_51_samples.csv')


def fig2(w):
    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, 2.5), layout='constrained')
    panels = [('Ca', r'Ca$^{2+}$ (' + UMOL + ')'), ('K', r'K$^{+}$ (' + UMOL + ')'), ('Mn', 'Mn (' + UMOL + ')')]
    for ax, (v, title) in zip(axes, panels):
        for camp in ('C1', 'C2'):
            for est in ('M', 'J'):
                s = w[(w.camp == camp) & (w.est == est)].sort_values('h')
                ax.plot(s.h + 1, s[v], ls=STATION[est][2], marker=STATION[est][1], color=CAMP[camp][1],
                        ms=3.6, mec=EDGE, mew=0.4, lw=1.0)
        ax.set_title(title)
        ax.set_xlabel('Hour of tidal cycle')
        ax.set_xticks(range(1, 14, 2))
        ax.margins(0.05)
    handles = [Line2D([], [], color='#555555', ls='--', marker='^', ms=4, mec=EDGE, mew=0.4, label='Upstream (U)'),
               Line2D([], [], color='#555555', ls='-', marker='o', ms=4, mec=EDGE, mew=0.4, label='Downstream (D)'),
               Line2D([], [], color=C1_COLOR, lw=2.2, label=CAMP['C1'][0]),
               Line2D([], [], color=C2_COLOR, lw=2.2, label=CAMP['C2'][0])]
    fig.legend(handles=handles, loc='outside lower center', ncols=4, handlelength=2.6, columnspacing=1.6)
    return fig


FIG3_VARS = [
    ('K', r'K$^{+}$ (' + UMOL + ')'), ('Ca', r'Ca$^{2+}$ (' + UMOL + ')'), ('Mg', r'Mg$^{2+}$ (' + UMOL + ')'),
    ('Na', r'Na$^{+}$ (' + UMOL + ')'), ('Mn', 'Mn (' + UMOL + ')'), ('Cu', 'Cu (' + UMOL + ')'),
    ('COT', r'TOC (mg L$^{-1}$)'), ('Alcalinidade', r'Alkalinity (mg CaCO$_{3}$ L$^{-1}$)'),
    ('Dureza', r'Hardness (mg CaCO$_{3}$ L$^{-1}$)'), ('Cl', r'Cl$^{-}$ (' + UMOL + ')'),
    ('SO4', r'SO$_{4}^{2-}$ (' + UMOL + ')'), ('H4SiO4', r'H$_{4}$SiO$_{4}$ (' + UMOL + ')')]


def effect(w, v):
    """Cliff's delta (rainy against less rainy) and the percentage change in the median, as in scripts/11_agua_final.py."""
    a = w.loc[w.camp == 'C1', v].dropna().astype(float).values
    b = w.loc[w.camp == 'C2', v].dropna().astype(float).values
    delta = (np.sum(b[None, :] > a[:, None]) - np.sum(b[None, :] < a[:, None])) / (len(a) * len(b))
    return delta, 100 * (np.median(b) - np.median(a)) / np.median(a)


def fig3(w):
    fig, axes = plt.subplots(3, 4, figsize=(FULL_W, 6.4), layout='constrained')
    for ax, (v, title) in zip(axes.flat, FIG3_VARS):
        lo, hi = np.nanmin(w[v]), np.nanmax(w[v])
        r = hi - lo
        ticks = []
        for i, camp in enumerate(('C1', 'C2')):
            s = w[(w.camp == camp) & w[v].notna()]
            q1, med, q3 = np.percentile(s[v], [25, 50, 75])
            xb = i - 0.14
            ax.add_patch(Rectangle((xb - 0.11, q1), 0.22, q3 - q1, facecolor=CAMP[camp][2], edgecolor='none', zorder=1))
            ax.plot([xb, xb], [s[v].min(), s[v].max()], color='#4D4D4D', lw=0.8, zorder=0)
            ax.plot([xb - 0.11, xb + 0.11], [med, med], color='black', lw=2.0, solid_capstyle='butt', zorder=2)
            off = swarm(s[v].values, 0.22)
            for est in ('M', 'J'):
                m = (s.est == est).values
                ax.scatter(i + 0.17 + off[m], s[v].values[m], marker=STATION[est][1], s=13, color=CAMP[camp][1],
                           edgecolor=EDGE, linewidth=0.4, zorder=3)
            ticks.append(f'{camp}\n(n={len(s)})')
        delta, dmed = effect(w, v)
        ax.text(0.03, 0.98, f'δ = {delta:+.2f}'.replace('-', '\u2212'), transform=ax.transAxes, fontsize=8, va='top')
        ax.text(0.03, 0.86, f'Δ = {dmed:+.1f}%'.replace('-', '\u2212'), transform=ax.transAxes, fontsize=8, va='top',
                color='#6B6B6B')
        ax.set_xticks([0, 1], ticks)
        ax.set_xlim(-0.45, 1.45)
        ax.set_ylim(lo - 0.06 * r, hi + 0.34 * r)
        ax.set_title(title)
    handles = [Line2D([], [], ls='none', marker='^', ms=5, color='#8C8C8C', mec=EDGE, mew=0.4, label='Upstream station (U)'),
               Line2D([], [], ls='none', marker='o', ms=5, color='#8C8C8C', mec=EDGE, mew=0.4, label='Downstream station (D)'),
               Patch(facecolor=C1_FILL, label=CAMP['C1'][0]), Patch(facecolor=C2_FILL, label=CAMP['C2'][0]),
               Line2D([], [], color='black', lw=2.0, label='Median')]
    fig.legend(handles=handles, loc='outside lower center', ncols=5, columnspacing=1.6)
    return fig


CORR_ORDER = ['Na', 'K', 'Ca', 'Mg', 'Mn', 'Sr', 'Ba', 'Dureza', 'Alcalinidade', 'COT', 'Cu', 'Zn', 'SO4', 'Cl', 'H4SiO4']
VAR_LABEL = {'Dureza': 'Hardness', 'Alcalinidade': 'Alkalinity', 'COT': 'TOC', 'SO4': r'SO$_{4}$', 'H4SiO4': r'H$_{4}$SiO$_{4}$'}


def repel(ax, texts, step_px=1.0, max_steps=400):
    """Place labels one by one, from the top down, each at the nearest height where it overlaps no label already placed."""
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    placed = []
    order = sorted(range(len(texts)), key=lambda k: -texts[k].get_window_extent(renderer).y0)
    for k in order:
        t = texts[k]
        x0, y0 = ax.transData.transform(t.get_position())
        for n in range(max_steps):
            d = ((n + 1) // 2) * step_px * (1 if n % 2 else -1)
            t.set_position(ax.transData.inverted().transform((x0, y0 + d)))
            bb = t.get_window_extent(renderer).expanded(1.03, 1.15)
            if not any(bb.overlaps(p) for p in placed):
                break
        placed.append(t.get_window_extent(renderer).expanded(1.03, 1.15))


def fig4(scores, loadings, var_pc, rho):
    fig = plt.figure(figsize=(FULL_W, 4.3), layout='constrained')
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.36])
    ax = fig.add_subplot(gs[0])
    for camp in ('C1', 'C2'):
        for est in ('M', 'J'):
            s = scores[(scores.camp == camp) & (scores.est == est)]
            lab = f"{CAMP[camp][0].split(' (')[0]} – {'upstream' if est == 'M' else 'downstream'}"
            ax.scatter(s.PC1, s.PC2, marker=STATION[est][1], s=26, color=CAMP[camp][1], edgecolor=EDGE,
                       linewidth=0.4, zorder=3, label=lab)
    ax.axhline(0, color='#B3B3B3', lw=0.6, zorder=0)
    ax.axvline(0, color='#B3B3B3', lw=0.6, zorder=0)
    scale = 4.0
    texts = []
    for v, (l1, l2) in loadings.iterrows():
        x, y = scale * l1, scale * l2
        ax.annotate('', xy=(x, y), xytext=(0, 0), zorder=2,
                    arrowprops=dict(arrowstyle='-|>', color='#6B6B6B', lw=0.7, mutation_scale=6, shrinkA=0, shrinkB=0))
        r = np.hypot(x, y)
        ux, uy = x / r, y / r
        texts.append(ax.text(x + 0.12 * ux, y + 0.12 * uy, VAR_LABEL.get(v, v), fontsize=7, color='#404040',
                             ha='left' if ux >= 0 else 'right', va='center', zorder=4,
                             path_effects=[matplotlib.patheffects.withStroke(linewidth=2.2, foreground='white')]))
    ax.set_xlabel(f'PC1 ({var_pc[0]:.1f}%)')
    ax.set_ylabel(f'PC2 ({var_pc[1]:.1f}%)')
    ax.margins(0.06)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncols=2, handletextpad=0.3, columnspacing=1.0)
    letter(ax, '(a)', dx=-0.14, dy=1.02)

    axh = fig.add_subplot(gs[1])
    n = len(CORR_ORDER)
    m = np.full((n, n), np.nan)
    for i, a in enumerate(CORR_ORDER):
        for j, b in enumerate(CORR_ORDER):
            m[i, j] = 1.0 if i == j else rho.get((a, b), rho.get((b, a)))
    im = axh.imshow(m, cmap='RdBu_r', vmin=-1, vmax=1, aspect='equal')
    for i in range(n):
        for j in range(n):
            if i != j:
                txt = f'{m[i, j]:.2f}'.replace('0.', '.').replace('-', '−')
                axh.text(j, i, txt, ha='center', va='center', fontsize=7,
                         color='white' if abs(m[i, j]) >= 0.55 else 'black')
    labels = [VAR_LABEL.get(v, v) for v in CORR_ORDER]
    axh.set_xticks(range(n), labels, rotation=90)
    axh.set_yticks(range(n), labels)
    axh.tick_params(length=2)
    for sp in axh.spines.values():
        sp.set_visible(True)
    cb = fig.colorbar(im, ax=axh, fraction=0.035, pad=0.015, aspect=30, ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_label('Spearman ρ')
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_linewidth(0.6)
    letter(axh, '(b)', dx=-0.2, dy=1.02)
    repel(ax, texts)
    return fig


def load_fig4(repo):
    out = Path(repo) / 'outputs'
    scores = pd.read_csv(out / 'T_PCA_scores.csv')
    loadings = pd.read_csv(out / 'TS3_PCA_cargas.csv', index_col=0)
    pca = json.load(open(out / 'R_pca.json'))
    pairs = pd.read_csv(out / 'TS4_correlacoes.csv')
    rho = {tuple(p.split('-')): r for p, r in zip(pairs.par, pairs.rho)}
    return scores, loadings, (pca['pc1'], pca['pc2']), rho


KNA_C1, KNA_C2 = '#8B2A0E', '#C8382F'
RATIOS = [('Ca/Mg', 'Ca', 'Mg'), ('Ca/K', 'Ca', 'K'), ('Na/K', 'Na', 'K')]


def load_fig5(repo):
    repo = Path(repo)
    w = load_water(repo)
    si = pd.read_csv(repo / 'outputs' / 'T3b_solo_media_perfil.csv')
    mol = pd.DataFrame({'Ilha': si.Ilha, 'Ca': si.Ca / 2, 'Mg': si.Mg / 2, 'K': si.K, 'Na': si.Na})
    sel = {c: pd.read_csv(repo / 'outputs' / f'T5_seletividade_{c}.csv').set_index('Ilha') for c in ('C1', 'C2')}
    return w, mol, sel


def fig5(w, mol, sel):
    fig = plt.figure(figsize=(FULL_W, 3.35), layout='constrained')
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.12])
    ax = fig.add_subplot(gs[0])
    for g, (name, a, b) in enumerate(RATIOS):
        for k, camp in enumerate(('C1', 'C2')):
            s = w[w.camp == camp]
            vals = (s[a] / s[b]).values
            x0 = g - 0.27 + 0.27 * k
            ax.scatter(x0 + swarm(np.log10(vals), 0.13, nbins=10, step=0.03), vals, s=12, marker='o',
                       color=CAMP[camp][1], edgecolor=EDGE, linewidth=0.35, zorder=3)
            ax.plot([x0 + 0.08, x0 + 0.16], [s[a].median() / s[b].median()] * 2, color='black', lw=1.6,
                    solid_capstyle='butt', zorder=4)
        sv = (mol[a] / mol[b]).values
        x0 = g + 0.27
        ax.scatter(x0 + swarm(np.log10(sv), 0.12, nbins=6, step=0.05), sv, s=26, marker='D', color=SOIL_COLOR,
                   edgecolor=EDGE, linewidth=0.4, zorder=3)
        ax.plot([x0 + 0.09, x0 + 0.17], [np.median(sv)] * 2, color='black', lw=1.6, solid_capstyle='butt', zorder=4)
    ax.axhline(1, color='#7F7F7F', lw=0.8, ls=':', zorder=0)
    ax.set_yscale('log')
    ax.set_yticks([0.2, 0.5, 1, 2, 5, 10, 20], ['0.2', '0.5', '1', '2', '5', '10', '20'])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks(range(3), [r[0] for r in RATIOS])
    ax.set_xlim(-0.55, 2.6)
    ax.set_ylabel('Molar ratio (log scale)')
    handles = [Line2D([], [], ls='none', marker='o', ms=4.5, color=C1_COLOR, mec=EDGE, mew=0.35, label='Water – less rainy (Jul 2022)'),
               Line2D([], [], ls='none', marker='o', ms=4.5, color=C2_COLOR, mec=EDGE, mew=0.35, label='Water – rainy (Apr 2023)'),
               Line2D([], [], ls='none', marker='D', ms=4.5, color=SOIL_COLOR, mec=EDGE, mew=0.4, label='Soil (6 islands, 0–20 cm profile)'),
               Line2D([], [], color='black', lw=1.6, label='Ratio of campaign medians (water); median of islands (soil)')]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncols=1, handletextpad=0.5)
    letter(ax, '(a)', dx=-0.16, dy=1.02)

    axb = fig.add_subplot(gs[1])
    order = [int(code[1:]) for code, _ in ISLANDS]
    x = np.arange(len(order))
    axb.bar(x - 0.19, sel['C1'].loc[order, 'sel_CaMg'], 0.38, color=C1_COLOR, edgecolor=EDGE, linewidth=0.4, label='Ca/Mg vs C1', zorder=2)
    axb.bar(x + 0.19, sel['C2'].loc[order, 'sel_CaMg'], 0.38, color=C2_COLOR, edgecolor=EDGE, linewidth=0.4, label='Ca/Mg vs C2', zorder=2)
    axb.axhline(1, color='#404040', lw=0.8, ls=':', zorder=1)
    axb.set_ylim(0, 1.42)
    axb.set_ylabel('Apparent selectivity Ca/Mg')
    axb.set_xticks(x, [n for _, n in ISLANDS], rotation=30, ha='right', rotation_mode='anchor')
    axr = axb.twinx()
    axr.spines['right'].set_visible(True)
    axr.plot(x, sel['C1'].loc[order, 'sel_KNa'], ls='--', marker='^', ms=4.5, color=KNA_C1, mec=EDGE, mew=0.4, lw=1.0, label='K/Na vs C1', zorder=3)
    axr.plot(x, sel['C2'].loc[order, 'sel_KNa'], ls='--', marker='v', ms=4.5, color=KNA_C2, mec=EDGE, mew=0.4, lw=1.0, label='K/Na vs C2', zorder=3)
    axr.set_yscale('log')
    axr.set_ylim(1.4, 30)
    axr.set_yticks([2, 3, 5, 10, 20], ['2', '3', '5', '10', '20'])
    axr.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axr.set_ylabel('Apparent selectivity K/Na (log scale)')
    h1, l1 = axb.get_legend_handles_labels()
    h2, l2 = axr.get_legend_handles_labels()
    axb.legend(h1 + h2, l1 + l2, loc='upper center', bbox_to_anchor=(0.5, -0.3), ncols=2, columnspacing=1.4)
    letter(axb, '(b)', dx=-0.16, dy=1.02)
    return fig


CPM_COLOR, GENOME_COLOR, MEAN_COLOR = '#4C72A0', '#55A868', '#C0392B'
GUILDS = [('K_captacao', r'K$^{+}$ uptake'), ('Mg_captacao', r'Mg$^{2+}$ uptake'),
          ('Na_homeostase', r'Na$^{+}$ homeostasis'), ('Fe_captacao', 'Fe acquisition')]


def load_fig6(repo):
    out = Path(repo) / 'outputs'
    cpm = pd.read_csv(out / 'T6_guildas_abundancia.csv', index_col=0)
    gen = pd.read_csv(out / 'T6b_guildas_por_genoma.csv', index_col=0)
    n_cog = pd.read_csv(out / 'T7_guilda_solo.csv').set_index('guilda')['n_COG']
    return cpm, gen, n_cog


def fig6(cpm, gen, n_cog):
    fig, axes = plt.subplots(2, 4, figsize=(FULL_W, 4.5), layout='constrained')
    cols = [code for code, _ in ISLANDS]
    x = np.arange(len(cols))
    for j, (g, name) in enumerate(GUILDS):
        for i, (tab, color) in enumerate(((cpm, CPM_COLOR), (gen, GENOME_COLOR))):
            ax = axes[i, j]
            vals = tab.loc[g, cols].astype(float).values
            ax.bar(x, vals, 0.78, color=color, edgecolor=EDGE, linewidth=0.4, zorder=2)
            ax.axhline(tab.loc[g, 'media'], color=MEAN_COLOR, ls='--', lw=1.0, zorder=3)
            cv = f"CV = {tab.loc[g, 'CV_pct']:.1f}%"
            ax.set_title(f'{name}\n{int(n_cog[g])} COGs · {cv}' if i == 0 else cv)
            ax.set_xticks(x, [n for _, n in ISLANDS] if i == 1 else [''] * len(x), rotation=35, ha='right',
                          rotation_mode='anchor')
            ax.set_xlim(-0.6, len(x) - 0.4)
            ax.set_ylim(0, vals.max() * 1.12)
    axes[0, 0].set_ylabel('Abundance (CPM)')
    axes[1, 0].set_ylabel('Copies per genome')
    letter(axes[0, 0], '(a)', dx=-0.42, dy=1.18)
    letter(axes[1, 0], '(b)', dx=-0.42, dy=1.1)
    return fig


if __name__ == '__main__':
    ROOT = Path(__file__).resolve().parents[1]
    OUT = ROOT / 'outputs' / 'figures'
    OUT.mkdir(parents=True, exist_ok=True)
    set_style()
    w = load_water(ROOT)
    figures = {2: lambda: fig2(w), 3: lambda: fig3(w), 4: lambda: fig4(*load_fig4(ROOT)),
               5: lambda: fig5(*load_fig5(ROOT)), 6: lambda: fig6(*load_fig6(ROOT))}
    for n, make in figures.items():
        fig = make()
        fig.savefig(OUT / f'Figure_{n}.pdf')
        plt.close(fig)
        print(f'written outputs/figures/Figure_{n}.pdf')
