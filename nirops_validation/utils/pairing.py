"""
Pairing of NIROPS flights with the perimeters of a matched fire.

Window rule: a flight pairs with a perimeter of time t when the flight lies in
[t + window_hr[0], t + window_hr[1]], both ends included. The default (-1 h, +1.5 h)
is the rule of the 12-hourly VIIRS perimeters: day perimeters at 13:30 local solar
time take flights from 12:30 to 15:00, night perimeters at 01:30 take flights from
00:30 to 03:00. Several flights in one window: the earliest is kept. If perimeters lie
closer together than the window length, one flight can pair with two perimeters.

Nearest rule: a flight pairs with the perimeter nearest to it in time.
"""
import pandas as pd

PAIRING_CONFIG = dict(
    window_hr=(-1.0, 1.5),
    one_flight_per_perimeter=True,
    # Drop each fire's last NIROPS perimeter and last perimeter of the product: fires
    # are matched on them.
    exclude_last=True,
)


def pair_window(flight_utc, perim_utc, config=PAIRING_CONFIG):
    """
    Flights of one fire paired with its perimeters by the window rule.

    Parameters
    ----------
    flight_utc : pandas.Series
        Flight times (tz-aware UTC); the index is kept as `nirops_row`.
    perim_utc : pandas.Series
        Perimeter times (tz-aware UTC); the index is kept as `perim_row`.
    config : dict
        window_hr, one_flight_per_perimeter.

    Returns
    -------
    pandas.DataFrame
        One row per pair: nirops_row, perim_row, perim_utc, flight_utc, offset_hr
        (flight minus perimeter time).
    """
    a, b = (pd.Timedelta(hours=h) for h in config['window_hr'])
    flights = pd.DataFrame({'nirops_row': flight_utc.index.to_numpy(),
                            'flight_utc': flight_utc.reset_index(drop=True)})
    rows = []
    for perim_row, t in perim_utc.items():
        inside = flights[(flights['flight_utc'] >= t + a) & (flights['flight_utc'] <= t + b)]
        if inside.empty:
            continue
        if config['one_flight_per_perimeter']:
            inside = inside.sort_values('flight_utc').iloc[[0]]
        for f in inside.itertuples(index=False):
            rows.append(dict(nirops_row=f.nirops_row, perim_row=perim_row, perim_utc=t,
                             flight_utc=f.flight_utc,
                             offset_hr=(f.flight_utc - t).total_seconds() / 3600))
    return pd.DataFrame(rows, columns=['nirops_row', 'perim_row', 'perim_utc',
                                       'flight_utc', 'offset_hr'])


def nearest_time(t, times):
    """
    Time in `times` nearest to `t`.

    Parameters
    ----------
    t : pandas.Timestamp
    times : sequence of pandas.Timestamp

    Returns
    -------
    pandas.Timestamp
    """
    return min(times, key=lambda x: abs(x - t))


def drop_last_perimeter(perims):
    """
    Perimeters of the product without each fire's last one.

    Parameters
    ----------
    perims : pandas.DataFrame
        fire_id, time_utc.

    Returns
    -------
    pandas.DataFrame
    """
    last = perims['time_utc'].groupby(perims['fire_id']).idxmax()
    return perims.drop(index=last.values)
