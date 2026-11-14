"""
Figures of the three comparisons, in matplotlib defaults.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import shapely  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from utils.toa import SPREAD_SETS, share_within_curve, spread_sets  # noqa: E402

REF_LINE = dict(color='gray', ls='--', lw=0.8, zorder=0)
RULE_LABELS = {'nearest': 'Nearest perimeter', 'window': 'Window rule'}
SPREAD_COLORS = {'all': '#3b0f70', 'pixel': '#b73779', 'fastest_third': '#fc8961'}
WITHIN_X_MAX_HR = 72
DELTA_MAP_HR = 48


def save(fig, path_base):
    """Write a figure as PNG (300 dpi) and PDF and close it."""
    fig.savefig(f'{path_base}.png', dpi=300)
    fig.savefig(f'{path_base}.pdf')
    plt.close(fig)


def letter(ax, text, title=None):
    """Panel letter, with an optional title, above the upper left corner."""
    ax.set_title(f'{text}  {title}' if title else text, loc='left', fontweight='bold')


def fig_ratio(pairs, classes, path_base):
    """
    (a) Median ratio of flight IoU to final IoU per fire; (b) ratio per flight against
    the growth stage, with the median and IQR per stage class.

    Parameters
    ----------
    pairs : pandas.DataFrame
        perimeters.add_ratio output.
    classes : pandas.DataFrame
        perimeters.ratio_classes output.
    path_base : str
        Output path without extension.
    """
    per_fire = pairs.groupby('nirops_id')['iou_ratio'].median()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout='constrained')
    axes[0].hist(per_fire.clip(upper=1.2), bins=np.arange(0.0, 1.21, 0.05))
    axes[0].axvline(per_fire.median(), color='k', lw=1, ls=':')
    axes[0].axvline(1.0, **REF_LINE)
    axes[0].set_xlabel('Median of flight IoU / final IoU per fire')
    axes[0].set_ylabel('Fires')
    stage = pairs['growth_stage'].clip(upper=1.0)
    axes[1].scatter(stage, pairs['iou_ratio'], s=6, alpha=0.4, linewidths=0)
    mid = (classes['stage_lo'] + classes['stage_hi']) / 2
    axes[1].errorbar(mid, classes['median'],
                     yerr=[classes['median'] - classes['q25'],
                           classes['q75'] - classes['median']],
                     xerr=(classes['stage_hi'] - classes['stage_lo']) / 2,
                     fmt='o', color='tab:red', capsize=0, label='Median and IQR per class')
    axes[1].axhline(1.0, **REF_LINE)
    axes[1].set_xlim(0, 1.02)
    axes[1].set_xlabel('Growth stage: NIROPS area at the flight / final NIROPS area')
    axes[1].set_ylabel('Flight IoU / final IoU')
    axes[1].legend(frameon=False, loc='lower right')
    letter(axes[0], 'a')
    letter(axes[1], 'b')
    save(fig, path_base)


def fig_heat_pr(pr, chance, values, path_base, max_points=5):
    """
    Precision and recall of each line type against heat, one panel per pairing rule.
    Bars: pooled over mappings. Dot and whiskers: median and IQR over fires; with
    `max_points` fires or fewer, the value of each fire as a point. Dashed: chance
    levels of a line drawn at random on the perimeter.

    Parameters
    ----------
    pr, chance, values : pandas.DataFrame
        lines.precision_recall, lines.chance_levels and lines.per_fire_values outputs.
    path_base : str
    """
    types = list(dict.fromkeys(pr['line_type']))
    colors = dict(zip(types, plt.get_cmap('tab10').colors))
    width = 0.8 / len(types)
    rules = [r for r in ('nearest', 'window') if r in set(pr['rule'])]
    fig, axes = plt.subplots(1, len(rules), figsize=(5 * len(rules), 4), sharey=True,
                             layout='constrained', squeeze=False)
    chance_line = dict(color='#555555', ls='--', lw=0.9, zorder=4)
    for ax, rule, let in zip(axes[0], rules, 'ab'):
        r = pr[pr['rule'] == rule]
        as_points = values.loc[values['rule'] == rule, 'fire_id'].nunique() <= max_points
        for k, t in enumerate(types):
            for g, meas in enumerate(('precision', 'recall')):
                row = r[(r['line_type'] == t) & (r['measure'] == meas)].iloc[0]
                x = g + (k - (len(types) - 1) / 2) * width
                ax.bar(x, row['pooled'], width, color=colors[t])
                if meas == 'recall':
                    lev = chance[(chance['rule'] == rule)
                                 & (chance['line_type'] == t)]['recall'].iloc[0]
                    ax.plot([x - width / 2, x + width / 2], [lev] * 2, **chance_line)
                if as_points:
                    v = values[(values['rule'] == rule) & (values['line_type'] == t)
                               & (values['measure'] == meas)]['value'].to_numpy()
                    dx = np.linspace(-0.06, 0.06, len(v)) * width if len(v) > 1 else [0]
                    ax.scatter(x + np.asarray(dx), v, s=14, facecolors='white',
                               edgecolors='k', linewidths=0.6, zorder=5)
                else:
                    ax.errorbar(x, row['fire_median'],
                                yerr=[[row['fire_median'] - row['fire_q25']],
                                      [row['fire_q75'] - row['fire_median']]],
                                fmt='o', color='k', ms=3, lw=0.7, capsize=2, zorder=5)
        lev = chance[chance['rule'] == rule]['precision'].iloc[0]
        ax.plot([-0.45, 0.45], [lev] * 2, **chance_line)
        ax.set_xticks([0, 1], ['Precision', 'Recall'])
        ax.set_ylim(0, 1.05)
        letter(ax, let, RULE_LABELS[rule])
    axes[0][0].set_ylabel('Fraction of line length')
    handles = [Patch(color=colors[t], label=t) for t in types]
    handles.append(Line2D([], [], color='#555555', ls='--', label='Chance level'))
    fig.legend(handles=handles, loc='outside upper center', ncol=len(handles))
    save(fig, path_base)


def fig_toa(cells, example, path_base):
    """
    (a-c) Example fire: NIROPS TOA on the outline cells, the product's TOA and the
    difference, relative to the first NIROPS flight; (d) median difference per fire and
    (e) share of a fire's cells within +-x h, each for three nested sets of cells by
    spread rate (toa.spread_sets).

    Parameters
    ----------
    cells : pandas.DataFrame
        Cell table of all fires (toa.fire_cells rows with nirops_id).
    example : dict
        Rasters of the example fire (toa.fire_cells), plus perims (its NIROPS
        perimeters in the raster CRS, sorted by time) and t0 (hours of its first
        flight).
    path_base : str
    """
    fig = plt.figure(figsize=(12, 8), layout='constrained')
    gs = fig.add_gridspec(2, 6, height_ratios=[1.15, 1.0])
    maps = [fig.add_subplot(gs[0, 2 * k:2 * k + 2]) for k in range(3)]
    tf = example['transform']
    nrows, ncols = example['model'].shape
    extent = (tf.c, tf.c + tf.a * ncols, tf.f + tf.e * nrows, tf.f)
    nir = example['nirops'] - example['t0']
    mod = example['model'] - example['t0']
    vmin = np.nanmin([np.nanmin(nir), np.nanmin(mod)])
    vmax = np.nanmax([np.nanmax(nir), np.nanmax(mod)])
    im0 = maps[0].imshow(nir, vmin=vmin, vmax=vmax, extent=extent)
    maps[1].imshow(mod, vmin=vmin, vmax=vmax, extent=extent)
    im2 = maps[2].imshow(example['delta'], cmap='RdBu',
                         norm=TwoSlopeNorm(0, -DELTA_MAP_HR, DELTA_MAP_HR), extent=extent)
    shades = plt.get_cmap('YlOrRd')(np.linspace(0.25, 1.0, len(example['perims'])))
    for g, col in zip(example['perims'].geometry, shades):
        for ring in shapely.get_parts(g.boundary):
            xy = np.asarray(ring.coords)
            maps[0].plot(xy[:, 0], xy[:, 1], color=col, lw=0.4)
    for ax in maps:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.colorbar(im0, ax=maps[:2], label='Time since the first NIROPS flight (h)',
                 location='bottom', shrink=0.85, aspect=40)
    fig.colorbar(im2, ax=maps[2], label='Time of arrival difference (h)',
                 location='bottom', shrink=0.85, aspect=20, extend='both')
    ax_d = fig.add_subplot(gs[1, :3])
    ax_e = fig.add_subplot(gs[1, 3:])
    masks, tercile = spread_sets(cells)
    d = cells.dropna(subset=['delta_toa_hr'])
    labels = {'all': 'All cells', 'pixel': '≥ 1 VIIRS pixel per 12 h',
              'fastest_third': f'Fastest third, > {tercile:.0f} m/h'}
    bins = np.arange(-96, 97, 6)
    ax_d.axvline(0, color='k', lw=0.5, zorder=0)
    for name in SPREAD_SETS:
        sub = d[masks[name]]
        if sub.empty:
            continue
        med = sub.groupby('nirops_id')['delta_toa_hr'].median()
        w = np.full(len(med), 1 / len(med))
        ax_d.hist(med.clip(-96, 96), bins=bins, weights=w, histtype='step',
                  color=SPREAD_COLORS[name])
        ax_d.axvline(med.median(), color=SPREAD_COLORS[name], lw=1.4, ls=':')
        curve = share_within_curve(sub, np.arange(0, WITHIN_X_MAX_HR + 1))
        ax_e.fill_between(curve['hours'], curve['q25'], curve['q75'],
                          color=SPREAD_COLORS[name], alpha=0.15, linewidth=0)
        ax_e.plot(curve['hours'], curve['median'], color=SPREAD_COLORS[name],
                  label=f'{labels[name]} ({med.size} fires)')
    ax_d.set_xlabel('Median time of arrival difference per fire (h)')
    ax_d.set_ylabel('Share of fires')
    for x in (12, 24):
        ax_e.axvline(x, **REF_LINE)
    ax_e.set_xlim(0, WITHIN_X_MAX_HR)
    ax_e.set_ylim(0, 1)
    ax_e.set_xlabel('Bound of the time of arrival difference (h)')
    ax_e.set_ylabel('Share of cells within the bound')
    ax_e.legend(frameon=False, loc='lower right')
    for ax, let, title in zip(maps + [ax_d, ax_e], 'abcde',
                              ('NIROPS', 'Product', 'Product − NIROPS', None, None)):
        letter(ax, let, title)
    save(fig, path_base)
