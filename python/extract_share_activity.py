import os, pandas as pd
from pathlib import Path
ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_ROOT", "."))
OUT_ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_OUT", ROOT / "out"))
raw = str(Path(os.environ.get("SHARE_RAW_FILE", ROOT / "data" / "H_SHARE_f2.dta")))
out = str(OUT_ROOT / "week2")
week1 = str(OUT_ROOT / "week1")

year2wave = {2004:1, 2006:2, 2010:4, 2012:5, 2014:6, 2016:7, 2019:8}
cols = ["mergeid"]
for w in [1,2,4,5,6,7,8]:
    cols += [f"r{w}vgactx", f"r{w}mdactx"]

d = pd.read_stata(raw, columns=cols)
print("SHARE raw rows", len(d), "mergeid sample", d["mergeid"].head(3).tolist())

# active = at least weekly moderate OR vigorous activity (codes 1,2,3)
def code_num(x):
    if pd.isna(x):
        return None
    s = str(x)
    try:
        return int(s.split(".")[0])
    except Exception:
        return None

long = []
for w in [1,2,4,5,6,7,8]:
    vg = d[f"r{w}vgactx"].map(code_num)
    md = d[f"r{w}mdactx"].map(code_num)
    weekly_vg = vg.isin([1,2,3])
    weekly_md = md.isin([1,2,3])
    long.append(pd.DataFrame({
        "id": d["mergeid"].astype(str),
        "wave": w,
        "active_weekly": (weekly_vg | weekly_md).astype("Int64"),
        "vgactx": vg,
        "mdactx": md,
    }))
act = pd.concat(long, ignore_index=True)
act = act[act[["vgactx","mdactx"]].notna().any(axis=1)]
act.to_csv(os.path.join(out, "share_activity_person_wave.csv"), index=False, encoding="utf-8")

# attach to incident cases using prev_year -> prev wave
inc = pd.read_csv(os.path.join(week1, "share_incident_cases.csv"))
inc["prev_wave"] = inc["prev_year"].map(year2wave)
inc = inc.merge(act[["id","wave","active_weekly"]].rename(columns={"wave":"prev_wave"}),
                on=["id","prev_wave"], how="left")
inc.to_csv(os.path.join(out, "share_incident_with_activity.csv"), index=False, encoding="utf-8")
print("Incident cases", len(inc), "with prev activity", inc["active_weekly"].notna().sum(),
      "active rate", round(inc["active_weekly"].mean(), 3))

# attach same constant exposure to transition table
tr = pd.read_csv(os.path.join(week1, "share_transitions.csv"))
expo = inc[["id","active_weekly"]].drop_duplicates("id").rename(columns={"active_weekly":"raw_active_prev"})
tr = tr.merge(expo, on="id", how="left")
tr.to_csv(os.path.join(out, "share_transitions_with_activity.csv"), index=False, encoding="utf-8")
print("Transitions", len(tr), "with exposure", tr["raw_active_prev"].notna().sum())
