import os, pandas as pd
from pathlib import Path
ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_ROOT", "."))
OUT_ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_OUT", ROOT / "out"))
raw = str(Path(os.environ.get("KLOSA_RAW_FILE", ROOT / "data" / "H_KLoSA_e2.dta")))
out = str(OUT_ROOT / "week2")
week1 = str(OUT_ROOT / "week1")
year2wave = {2010:3, 2012:4, 2014:5, 2016:6, 2018:7, 2020:8}

cols = ["pid"] + [f"r{w}vigact" for w in range(1,9)]
d = pd.read_stata(raw, columns=cols)
d["pid"] = d["pid"].astype(int)
long = []
for w in range(1,9):
    v = d[f"r{w}vigact"].astype(str)
    active = v.map(lambda s: 1 if s.strip().startswith("1") else (0 if s.strip().startswith("0") else None))
    long.append(pd.DataFrame({"id": d["pid"], "wave": w, "active_weekly": active}))
act = pd.concat(long, ignore_index=True)
act = act[act["active_weekly"].notna()]
act.to_csv(os.path.join(out, "klosa_activity_person_wave.csv"), index=False, encoding="utf-8")

inc = pd.read_csv(os.path.join(week1, "klosa_incident_cases.csv"))
inc["prev_wave"] = inc["prev_year"].map(year2wave)
inc = inc.merge(act[["id","wave","active_weekly"]].rename(columns={"wave":"prev_wave"}),
                on=["id","prev_wave"], how="left")
inc.to_csv(os.path.join(out, "klosa_incident_with_activity.csv"), index=False, encoding="utf-8")
print("Incident", len(inc), "with prev activity", inc["active_weekly"].notna().sum(),
      "active rate", round(inc["active_weekly"].mean(),3))

tr = pd.read_csv(os.path.join(week1, "klosa_transitions.csv"))
expo = inc[["id","active_weekly"]].drop_duplicates("id").rename(columns={"active_weekly":"raw_active_prev"})
tr = tr.merge(expo, on="id", how="left")
tr.to_csv(os.path.join(out, "klosa_transitions_with_activity.csv"), index=False, encoding="utf-8")
print("Transitions", len(tr), "with exposure", tr["raw_active_prev"].notna().sum())
