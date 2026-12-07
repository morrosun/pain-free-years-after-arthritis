import os, pandas as pd
from pathlib import Path
ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_ROOT", "."))
OUT_ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_OUT", ROOT / "out"))

OUT = str(OUT_ROOT / "week5_s3")
W2 = str(OUT_ROOT / "week2")
year2wave = {2004: 1, 2006: 2, 2010: 4, 2012: 5, 2014: 6, 2016: 7, 2019: 8}

# same activity definition as extract_share_activity.py: weekly moderate OR vigorous (codes 1-3)
act = pd.read_csv(os.path.join(W2, "share_activity_person_wave.csv"))
act["id"] = act["id"].astype(str)
act["active_weekly"] = (act["vgactx"].isin([1, 2, 3]) | act["mdactx"].isin([1, 2, 3])).astype(int)

tr = pd.read_csv(os.path.join(OUT, "share_w7_transitions.csv"))
tr["id"] = tr["id"].astype(str)
inc = pd.read_csv(os.path.join(OUT, "share_w7_incident_cases.csv"))
inc["id"] = inc["id"].astype(str)
inc["prev_wave"] = inc["prev_year"].map(year2wave)
inc = inc.merge(act[["id", "wave", "active_weekly"]].rename(columns={"wave": "prev_wave"}),
                on=["id", "prev_wave"], how="left")
print("incident cases", len(inc), "with exposure", inc["active_weekly"].notna().sum(),
      "active rate", round(inc["active_weekly"].mean(), 3))
print("by prev_year:", inc.groupby("prev_year")["active_weekly"].agg(["count", "mean"]).to_dict())

expo = inc[["id", "active_weekly"]].drop_duplicates("id").rename(columns={"active_weekly": "raw_active_prev"})
tr = tr.drop(columns=[c for c in ["raw_active_prev"] if c in tr.columns]).merge(expo, on="id", how="left")
tr.to_csv(os.path.join(OUT, "share_w7_transitions_expo.csv"), index=False, encoding="utf-8")
inc.to_csv(os.path.join(OUT, "share_w7_incident_expo.csv"), index=False, encoding="utf-8")
print("transitions", len(tr), "with exposure", tr["raw_active_prev"].notna().sum(),
      "deaths", (tr["state_to"] == 4).sum())
print("year counts:", tr["year"].value_counts().sort_index().to_dict())
