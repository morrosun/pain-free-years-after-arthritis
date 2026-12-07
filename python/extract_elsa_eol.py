import pandas as pd, os
from pathlib import Path
ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_ROOT", "."))
OUT_ROOT = Path(os.environ.get("ARTHRITIS_PAINKEEP_OUT", ROOT / "out"))
base = str(Path(os.environ.get("ELSA_EOL_DIR", ROOT / "data" / "elsa_eol")))
out = str(OUT_ROOT / "week2" / "elsa_eol_deaths.csv")

df = pd.read_stata(os.path.join(base, "h_elsa_eol_a2.dta"), convert_categoricals=False)
keep = df[["idauniqc", "raxyear", "raxseason", "radage", "raxtiwy", "raxtiwm",
           "radtoivwy", "radtoivwm"]].copy()
keep["idauniqc"] = keep["idauniqc"].astype(str).str.strip()
keep = keep[keep["raxyear"].notna()].copy()
keep["death_year"] = keep["raxyear"].astype(int)

# reconstruct death month from the eol interview date minus the reported gap when possible
keep["death_month"] = (keep["raxtiwm"] - keep["radtoivwm"]).clip(lower=1, upper=12)
print("rows with death year:", len(keep))
print("death year distribution:")
print(keep["death_year"].value_counts().sort_index().to_string())
print("\nseason distribution:")
print(keep["raxseason"].value_counts().to_string())
print("\nreconstructed month distribution:")
print(keep["death_month"].value_counts().sort_index().to_string())
print("\nunique persons:", keep["idauniqc"].nunique())
keep[["idauniqc", "death_year", "raxseason", "death_month", "radage"]].to_csv(out, index=False)
print("\nwritten:", out)

# compare coverage with the harmonized radyear
import glob
print("\n--- cross-check against harmonized radyear ---")
p2 = str(Path(os.environ.get("AGING_DB_R", ROOT / "data" / "AGING_DB_R")) / "elsa.RData")
print("(handled in R)")
