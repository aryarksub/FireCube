import pandas as pd

SPOT_CHECK_COLS = ['Event_ID', 'Incid_Name', 'BurnBndAc', 'duration_days', 'n_feds_times', 'Ig_Date', 'start_offset_hours',
                   'mtbs_iou', 'feds_mtbs_iou', 'cube_in_mtbs_frac', 'mtbs_in_cube_frac', 'mtbs_outside_extent_frac',
                   'exclusion_reasons', 'decision']


def exclusion_table(fires, by, enabled):
    """
    Get include/exclude counts per group (fires with a decision), with the number failing each enabled filter.

    Args:
        fires (DataFrame): Per-fire table with decisions.
        by (str): Column to group by.
        enabled (list): Names of enabled filters.

    Returns:
        DataFrame: Counts per group.
    """
    df = fires[fires['decision'] != 'not evaluated']
    g = df.groupby(by, observed=True)
    out = pd.DataFrame({
        'fires': g.size(),
        'included': g['decision'].apply(lambda s: int((s == 'include').sum())),
        'excluded': g['decision'].apply(lambda s: int((s == 'exclude').sum())),
    })
    out['pct_excluded'] = (100 * out['excluded'] / out['fires']).round(1)
    for name in enabled:
        out[f'fail_{name}'] = g[f'pass_{name}'].apply(lambda s: int((s == False).sum()))
    out['median_mtbs_iou'] = g['mtbs_iou'].median().round(3)
    return out


def summary_tables(result):
    """
    Get exclusion tables by fire size, duration, incident type, year, and region.

    Args:
        result (FilterResult): Result of apply_filters.

    Returns:
        dict: Dictionary mapping table titles to tables.
    """
    groups = {
        'Fire size (BurnBndAc, acres)': 'size_bin',
        'Duration in cube (days, first to last FEDS step)': 'duration_bin',
        'Incident type': 'Incid_Type',
        'Year': 'Year',
        'Region': 'region',
    }
    return {title: exclusion_table(result.fires, col, result.enabled) for title, col in groups.items()}


def state_table(result, top_n=10):
    """
    Get the exclusion table for the states with the most decided fires.

    Args:
        result (FilterResult): Result of apply_filters.
        top_n (int, optional): Number of states to keep. Defaults to 10.

    Returns:
        DataFrame: Counts per state.
    """
    return exclusion_table(result.fires, 'state', result.enabled).sort_values('fires', ascending=False).head(top_n)


def size_duration_table(fires):
    """
    Get the percent excluded for each size x duration combination (count of decided fires in parentheses).

    Args:
        fires (DataFrame): Per-fire table with decisions.

    Returns:
        DataFrame: Table of formatted percentages (rows: size bins, columns: duration bins).
    """
    ev = fires[fires['decision'] != 'not evaluated']
    pct = ev.pivot_table(index='size_bin', columns='duration_bin', values='decision',
                         aggfunc=lambda s: 100 * (s == 'exclude').mean(), observed=True)
    cnt = ev.pivot_table(index='size_bin', columns='duration_bin', values='decision', aggfunc='size', observed=True)
    return pct.round(1).astype(str).where(cnt.notna(), '') + cnt.map(lambda c: f' ({int(c)})' if pd.notna(c) else '')


def sensitivity_table(result, thresholds):
    """
    Get how many fires would be excluded at other IoU thresholds, using fires with an MTBS IoU. 'IoU filter only'
    ignores the other filters; 'all enabled filters' adds the other enabled filters at their settings.

    Args:
        result (FilterResult): Result of apply_filters.
        thresholds (list): IoU thresholds to evaluate.

    Returns:
        DataFrame: Exclusion counts and percentages per threshold.
    """
    fires = result.fires
    has_iou = fires['mtbs_iou'].notna()
    other_enabled = [n for n in result.enabled if n != 'iou']
    other_fail = result.failed.loc[has_iou, other_enabled].any(axis=1)
    iou_vals = fires.loc[has_iou, 'mtbs_iou']
    sensitivity = pd.DataFrame({'threshold': thresholds})
    sensitivity['excluded (IoU filter only)'] = [int((iou_vals < th).sum()) for th in thresholds]
    sensitivity['excluded (all enabled filters)'] = [int(((iou_vals < th) | other_fail).sum()) for th in thresholds]
    for col in ['excluded (IoU filter only)', 'excluded (all enabled filters)']:
        sensitivity[f'% {col}'] = (100 * sensitivity[col] / max(len(iou_vals), 1)).round(1)
    return sensitivity


def lowest_iou_fires(result, n=15):
    """
    Get the fires with the lowest IoU with MTBS, for spot checks.

    Args:
        result (FilterResult): Result of apply_filters.
        n (int, optional): Number of fires. Defaults to 15.

    Returns:
        DataFrame: Lowest-IoU fires.
    """
    fires = result.fires
    return fires[fires['mtbs_iou'].notna()].sort_values('mtbs_iou').reindex(columns=SPOT_CHECK_COLS).head(n)


def start_window_failures(result, n=30):
    """
    Get the fires whose first observation is furthest outside the start window, for spot checks.

    Args:
        result (FilterResult): Result of apply_filters.
        n (int, optional): Number of fires. Defaults to 30.

    Returns:
        DataFrame: Start-window failures (largest absolute offsets first).
    """
    fails = result.fires[result.failed['start_window']]
    order = fails['start_offset_hours'].abs().sort_values(ascending=False).index
    return fails.loc[order].reindex(columns=SPOT_CHECK_COLS).head(n)
