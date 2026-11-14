"""Compute fst_st / fst_ed (active fire-spread window) for every fire in
fireslist2012-2024.csv, using the per-fire perimeter time series in the
FEDS-MTBS geopackages. See fst_algorithm.py for the algorithm and readme_fst.md
for a full description. Writes an augmented fire list CSV next to the source
CSV, and prints/saves comparison statistics against the original tst/ted.
"""
import os
import time
import numpy as np
import pandas as pd
import pyogrio

from fst_algorithm import (compute_fst_st, compute_fst_ed, compute_active,
                           GAP_STEPS, AREA_FRAC_GUARD, AREA_FRAC_END)

DATA_DIR = "/Users/ychen17/GoogleDrive/My/My.Research/UCI/ProjectData/FEDS25MTBS"
IN_CSV = os.path.join(DATA_DIR, "fireslist2012-2024.csv")
OUT_CSV = os.path.join(DATA_DIR, "fireslist2012-2024_fst.csv")

HERE = os.path.dirname(os.path.abspath(__file__))


def n_skips_for(farea):
    """Re-derive how many isolated blip episodes were skipped, for diagnostics."""
    from fst_algorithm import find_episode
    n = len(farea)
    A_final = farea[-1]
    active = compute_active(farea)
    i = 0
    skips = 0
    for _ in range(n):
        nz = np.nonzero(active[i:])[0]
        if len(nz) == 0:
            return skips
        j = i + nz[0]
        end, n_active, gap, resumes = find_episode(active, j, n)
        frac_end = farea[end] / A_final if A_final > 0 else 1.0
        is_isolated_blip = (n_active == 1) and resumes and (gap >= GAP_STEPS) and (frac_end < AREA_FRAC_GUARD)
        if is_isolated_blip:
            skips += 1
            i = j + 1 + gap
            continue
        return skips
    return skips


def main():
    fl = pd.read_csv(IN_CSV, index_col=0)
    fl["tst"] = pd.to_datetime(fl["tst"])
    fl["ted"] = pd.to_datetime(fl["ted"])

    t0 = time.time()
    recs = []
    n_missing = 0
    for idx, row in fl.iterrows():
        yr = row["Year"]
        eid = row["Event_ID"]
        fnm = os.path.join(DATA_DIR, str(yr), f"{eid}.gpkg")
        if not os.path.exists(fnm):
            n_missing += 1
            recs.append(dict(idx=idx))
            continue

        df = pyogrio.read_dataframe(fnm, layer="perimeter", read_geometry=False)
        df["n_newpixels"] = df["n_newpixels"].astype(int)
        df["n_pixels"] = df["n_pixels"].astype(int)
        df = df.sort_values("t").reset_index(drop=True)

        t = df["t"].values
        n_new = df["n_newpixels"].values
        n_pix = df["n_pixels"].values
        farea = df["farea"].values
        n = len(df)
        A_final = farea[-1]

        si = compute_fst_st(farea)
        ei = compute_fst_ed(farea)
        nsk = n_skips_for(farea)

        tst = pd.Timestamp(t[0])
        ted = pd.Timestamp(t[-1])
        fst_st = pd.Timestamp(t[si])
        fst_ed = pd.Timestamp(t[ei])

        recs.append(dict(
            idx=idx,
            fst_st=fst_st,
            fst_ed=fst_ed,
            n_steps=n,
            n_skips_start=nsk,
            n_steps_removed_start=si,
            n_steps_removed_end=(n - 1) - ei,
            n_pixels_total=int(n_pix[-1]),
            n_pixels_excluded_start=int(n_pix[si]),
            n_pixels_excluded_end=int(n_pix[-1] - n_pix[ei]),
            farea_frac_at_fst_st=(farea[si] / A_final) if A_final > 0 else np.nan,
            farea_frac_at_fst_ed=(farea[ei] / A_final) if A_final > 0 else np.nan,
            start_shift_days=(fst_st - tst).total_seconds() / 86400,
            end_shift_days=(ted - fst_ed).total_seconds() / 86400,
        ))

    print(f"processed {len(fl)} fires in {time.time()-t0:.1f}s, missing files: {n_missing}")

    add = pd.DataFrame(recs).set_index("idx")
    out = fl.join(add)
    out["orig_duration_days"] = (out["ted"] - out["tst"]).dt.total_seconds() / 86400
    out["fst_duration_days"] = (out["fst_ed"] - out["fst_st"]).dt.total_seconds() / 86400

    cols = ["Year", "Incid_Name", "Event_ID", "BurnBndAc", "Incid_Type",
            "tst", "ted", "fst_st", "fst_ed",
            "orig_duration_days", "fst_duration_days",
            "start_shift_days", "end_shift_days",
            "n_steps", "n_skips_start",
            "n_steps_removed_start", "n_steps_removed_end",
            "n_pixels_total", "n_pixels_excluded_start", "n_pixels_excluded_end",
            "farea_frac_at_fst_st", "farea_frac_at_fst_ed",
            "lon0", "lon1", "lat0", "lat1"]
    out = out[cols]
    out.to_csv(OUT_CSV)
    print("wrote", OUT_CSV)
    return out


if __name__ == "__main__":
    main()
