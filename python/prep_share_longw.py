import os, glob, pandas as pd
from pathlib import Path
ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_ROOT", "."))
OUT_ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_OUT", ROOT / "out"))

LW = str(Path(os.environ.get("SHARE_LONGW_DIR", ROOT / "data" / "share_longw")))
OUT = str(OUT_ROOT / "week5_s3")
W2 = str(OUT_ROOT / "week2")
year2wave = {2012: 5, 2014: 6, 2016: 7, 2019: 8}

# start-wave longitudinal weight: dw_w{s} lives in the file that starts at wave s
files = {5: "w5w6", 6: "w6w7", 7: "w7w8", 8: "w8w9"}
rows = []
for s, tag in files.items():
    f = glob.glob(os.path.join(LW, f"*{tag}.dta"))[0]
    d = pd.read_stata(f, convert_categoricals=False)
    col = f"dw_w{s}"
    if col not in d.columns:
        print("MISSING", col, "in", tag, list(d.columns)); continue
    sub = pd.DataFrame({"id": d["mergeid"].astype(str), "start_wave": s,
                        "dw": pd.to_numeric(d[col], errors="coerce"),
                        "psu": d["psu"].astype(str), "stratum1": d["stratum1"].astype(str),
                        "country": d["country"]})
    print(tag, col, "rows", len(sub), "dw>0", (sub.dw > 0).sum(), "psu nonmissing", sub.psu.notna().sum())
    rows.append(sub)
lw = pd.concat(rows, ignore_index=True)
lw.to_csv(os.path.join(OUT, "share_longw_by_startwave.csv"), index=False, encoding="utf-8")

for name in ["share_transitions_with_activity.csv"]:
    pass

def attach(tr_path, out_path):
    tr = pd.read_csv(tr_path)
    tr["id"] = tr["id"].astype(str)
    tr["start_wave"] = tr["year"].map(year2wave)
    m = tr.merge(lw, on=["id", "start_wave"], how="left")
    print(os.path.basename(tr_path), "rows", len(tr), "with dw", m["dw"].notna().sum(),
          "dw>0", (m["dw"] > 0).sum())
    m.to_csv(out_path, index=False, encoding="utf-8")

attach(os.path.join(W2, "share_transitions_with_activity.csv"), os.path.join(OUT, "share_main_longw.csv"))
attach(os.path.join(OUT, "share_w7_transitions_expo.csv"), os.path.join(OUT, "share_w7_longw.csv"))
