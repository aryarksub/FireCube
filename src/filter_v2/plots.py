import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

# Shared chart styling: muted ink for text/axes, light grid, fixed series colors
INK, MUTED_INK, GRID, SURFACE = '#0b0b0b', '#52514e', '#e4e3df', '#fcfcfb'
PASS_COLOR, FAIL_COLOR = '#2a78d6', '#eb6834'
WINDOW_FILL = '#dbe8f8'
STYLE = {
    'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE, 'savefig.facecolor': SURFACE,
    'axes.edgecolor': GRID, 'axes.labelcolor': MUTED_INK, 'axes.titlecolor': INK, 'axes.titlesize': 12,
    'xtick.color': MUTED_INK, 'ytick.color': MUTED_INK, 'text.color': MUTED_INK,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
}


def save(fig, run_dir, name):
    """
    Save a figure as {name}.png in the run's output directory and close it.

    Returns:
        str: Path to the saved figure.
    """
    path = os.path.join(run_dir, f'{name}.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return path


def pass_fail_legend(ax, n_pass, n_fail, what, loc='upper left'):
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in (PASS_COLOR, FAIL_COLOR)],
              labels=[f'Passes {what} ({n_pass})', f'Fails {what} ({n_fail})'], loc=loc)


def plot_iou_hist(fires, iou_threshold, run_dir):
    """
    Plot the distribution of IoU with the MTBS final perimeter, colored by the IoU filter result.

    Returns:
        str: Path to the saved figure.
    """
    iou_vals = fires.loc[fires['mtbs_iou'].notna(), 'mtbs_iou']
    fig, ax = plt.subplots(figsize=(8, 4))
    counts, edges = np.histogram(iou_vals, bins=np.linspace(0, 1, 21))
    colors = [FAIL_COLOR if left < iou_threshold else PASS_COLOR for left in edges[:-1]]
    ax.bar(edges[:-1], counts, width=np.diff(edges), align='edge', color=colors, edgecolor=SURFACE, linewidth=2)
    ax.axvline(iou_threshold, color=INK, linestyle='--', linewidth=1)
    ax.annotate(f'threshold {iou_threshold:g}', (iou_threshold, 1), xycoords=('data', 'axes fraction'),
                xytext=(4, -4), textcoords='offset points', va='top', color=INK, fontsize=9)
    pass_fail_legend(ax, int((iou_vals >= iou_threshold).sum()), int((iou_vals < iou_threshold).sum()), 'IoU filter')
    ax.set(title='IoU per fire (cube final fire area vs. MTBS final perimeter)', xlabel='IoU with the MTBS final perimeter',
           ylabel='Fires', xlim=(0, 1))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='x', visible=False)
    return save(fig, run_dir, 'mtbs_iou_hist')


def plot_start_offset_hist(fires, start_window_hours, run_dir):
    """
    Plot the first cube observation relative to the estimated ignition (12-hour bins centered on multiples of 12 h;
    long tails grouped at the ends).

    Returns:
        str: Path to the saved figure.
    """
    lo_h, hi_h = start_window_hours
    offsets = fires['start_offset_hours'].dropna()
    cap_hi = max(hi_h + 36, 240)
    cap_lo = min(lo_h - 36, -168)
    edges = np.arange(12 * np.floor(cap_lo / 12) - 6, 12 * np.ceil(cap_hi / 12) + 18, 12)
    counts, edges = np.histogram(offsets.clip(cap_lo, cap_hi), bins=edges)
    centers = (edges[:-1] + edges[1:]) / 2
    in_window = (centers >= lo_h) & (centers <= hi_h)

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.axvspan(lo_h, hi_h, color=WINDOW_FILL, zorder=0)
    ax.bar(centers, counts, width=12, color=np.where(in_window, PASS_COLOR, FAIL_COLOR), edgecolor=SURFACE,
           linewidth=2)
    ax.annotate(f'window {lo_h:+g} h to {hi_h:+g} h', (hi_h, 1), xycoords=('data', 'axes fraction'),
                xytext=(4, -4), textcoords='offset points', va='top', color=INK, fontsize=9)
    pass_fail_legend(ax, int(offsets.between(lo_h, hi_h).sum()), int((~offsets.between(lo_h, hi_h)).sum()),
                     'start window', loc='upper right')
    ax.set(title='First cube fire observation relative to the estimated MTBS ignition (both in UTC)',
           xlabel=f'Hours after ignition (values beyond {cap_lo:g} / {cap_hi:g} h are grouped at the ends)',
           ylabel='Fires', xlim=(edges[0], edges[-1]))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='x', visible=False)
    return save(fig, run_dir, 'start_offset_hist')


def plot_pct_excluded_by_size_duration(tables, run_tag, run_dir):
    """
    Plot the share of fires excluded (all enabled filters), by size and by duration.

    Args:
        tables (dict): Summary tables (see summary.summary_tables).
        run_tag (str): Run tag (shown in the title).

    Returns:
        str: Path to the saved figure.
    """
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    panels = [
        (tables['Fire size (BurnBndAc, acres)'], 'By fire size (acres)', 'Acres'),
        (tables['Duration in cube (days, first to last FEDS step)'], 'By duration in cube (days)', 'Days'),
    ]
    for ax, (table, title, ylabel) in zip(axes, panels):
        y = np.arange(len(table))
        ax.barh(y, table['pct_excluded'], color=FAIL_COLOR, height=0.6)
        for yi, (pct_ex, n_ex, n) in enumerate(zip(table['pct_excluded'], table['excluded'], table['fires'])):
            ax.annotate(f'{n_ex}/{n}', (pct_ex, yi), xytext=(4, 0), textcoords='offset points', va='center',
                        fontsize=8)
        ax.set_yticks(y, [str(i) for i in table.index])
        ax.invert_yaxis()
        ax.set(title=title, xlabel='% of decided fires excluded', ylabel=ylabel, xlim=(0, 110))
        ax.grid(axis='y', visible=False)
    fig.suptitle(f'Excluded fires, all enabled filters ({run_tag}; labels: excluded / decided)', color=INK)
    fig.tight_layout()
    return save(fig, run_dir, 'pct_excluded_by_size_duration')


def plot_threshold_sensitivity(sensitivity, iou_threshold, thresholds, run_dir):
    """
    Plot the sensitivity of the exclusion rate to the IoU threshold.

    Args:
        sensitivity (DataFrame): Sensitivity table (see summary.sensitivity_table).

    Returns:
        str: Path to the saved figure.
    """
    fig, ax = plt.subplots(figsize=(7, 4))
    series = [('% excluded (IoU filter only)', 'IoU filter only', PASS_COLOR),
              ('% excluded (all enabled filters)', 'All enabled filters', FAIL_COLOR)]
    for col, label, color in series:
        ax.plot(sensitivity['threshold'], sensitivity[col], color=color, linewidth=2, label=label,
                marker='o', markersize=8, markeredgecolor=SURFACE, markeredgewidth=2)
    # Direct labels at the line ends, nudged apart so they never overlap when the lines meet
    x_end = sensitivity['threshold'].iloc[-1]
    label_y = None
    for y_end, label in sorted((sensitivity[col].iloc[-1], label) for col, label, _ in series):
        label_y = y_end if label_y is None else max(y_end, label_y + 7)
        ax.annotate(label, (x_end, y_end), xytext=(x_end + 0.03, label_y), va='center', color=INK, fontsize=9)
    ax.axvline(iou_threshold, color=INK, linestyle='--', linewidth=1)
    ax.legend(loc='upper left')
    ax.set(title='Exclusion rate vs. IoU threshold (IoU with MTBS)', xlabel='IoU threshold',
           ylabel='% of fires with an MTBS IoU excluded', ylim=(0, 100),
           xlim=(min(thresholds) - 0.05, max(thresholds) + 0.3))
    return save(fig, run_dir, 'threshold_sensitivity')


def make_all_plots(result, tables, sensitivity, settings, config, run_dir):
    """
    Create and save all plots of a run.

    Args:
        result (FilterResult): Result of filters.apply_filters.
        tables (dict): Summary tables (see summary.summary_tables).
        sensitivity (DataFrame): Sensitivity table (see summary.sensitivity_table).
        settings (RunSettings): Filter settings of the run.
        config (FilterConfig): Filtering configuration.
        run_dir (str): Output directory of the run.

    Returns:
        list: Paths to the saved figures.
    """
    with plt.rc_context(STYLE):
        return [
            plot_iou_hist(result.fires, settings.iou_threshold, run_dir),
            plot_start_offset_hist(result.fires, settings.start_window_hours, run_dir),
            plot_pct_excluded_by_size_duration(tables, result.run_tag, run_dir),
            plot_threshold_sensitivity(sensitivity, settings.iou_threshold, config.sensitivity_thresholds, run_dir),
        ]
