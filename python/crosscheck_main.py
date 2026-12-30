"""Cross-check of Table 1 against the R results. Run after run_all.R."""
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat

root = Path(__file__).resolve().parent.parent
data = root / "data"
files = pd.read_csv(root / "meps_files.csv", dtype=str)

YEARS = range(2018, 2025)
PRE, POST = (2018, 2019), (2021, 2022, 2023, 2024)
ANTIBIOTIC = {8, 9, 11, 12, 13, 14, 15, 16, 17, 18, 240, 406, 486, 499, 523, 524}
LOCAL = r"OPHTH|(?:^| )OTIC|OINT|CREAM|TOPIC|VAGIN|NEBUL|INHAL|(?:^| )GEL|(?:^| )LOTION|(?:^| )DROPS|(?:^| )NASAL"
CODES = {"cold": ["J00", "J06"], "bronch": ["J20", "J40"], "J00": ["J00"], "J06": ["J06"], "J40": ["J40"]}


def read(file_id, cols):
    with zipfile.ZipFile(data / f"{file_id}dta.zip") as z, tempfile.TemporaryDirectory() as tmp:
        name = [n for n in z.namelist() if n.lower().endswith(".dta") and "__MACOSX" not in n][0]
        path = z.extract(name, tmp)
        _, meta = pyreadstat.read_dta(path, metadataonly=True)
        df, _ = pyreadstat.read_dta(path, usecols=[c for c in cols if c in meta.column_names])
    return df


def fid(year, kind):
    return files.loc[(files.year == str(year)) & (files.file_type == kind), "file_id"].item()


pool = read("h36u24", ["DUPERSID", "PANEL", "STRA9624", "PSU9624"])
years = []
for y in YEARS:
    yy = f"{y % 100:02d}"
    p = read(fid(y, "FYC"), ["DUPERSID", "PANEL", "AGELAST", f"PERWT{yy}F"]).rename(columns={f"PERWT{yy}F": "w"})
    p = p[p.w > 0].merge(pool, on=["DUPERSID", "PANEL"], how="left")
    cond = read(fid(y, "COND"), ["DUPERSID", "CONDIDX", "ICD10CDX"])
    cond = cond[cond.ICD10CDX.isin(["J00", "J06", "J20", "J40"])]
    link = read(fid(y, "CLNK"), ["CONDIDX", "EVNTIDX", "EVENTYPE"]).drop_duplicates()
    link = link[link.CONDIDX.isin(cond.CONDIDX)]
    rx = read(fid(y, "RX"), ["LINKIDX", "RXFORM"] + [f"TC{j}{s}" for j in (1, 2, 3) for s in ("", "S1", "S2", "S3")])
    ab = np.zeros(len(rx), dtype=bool)
    for j in (1, 2, 3):
        if f"TC{j}" not in rx:
            continue
        sub = [rx[c].isin(ANTIBIOTIC) for c in (f"TC{j}S1", f"TC{j}S2", f"TC{j}S3") if c in rx]
        ab |= (rx[f"TC{j}"] == 1) & np.logical_or.reduce(sub)
    ab &= ~rx.RXFORM.fillna("").str.upper().str.contains(LOCAL, regex=True)
    ab_events = set(rx.LINKIDX[ab])
    clinical = set(link.CONDIDX[link.EVENTYPE.isin([1, 2, 3, 4])])
    with_ab = set(link.CONDIDX[(link.EVENTYPE == 8) & link.EVNTIDX.isin(ab_events)])
    cond = cond.assign(clin=cond.CONDIDX.isin(clinical), ab=cond.CONDIDX.isin(clinical & with_ab))
    for g, codes in CODES.items():
        c = cond[cond.ICD10CDX.isin(codes)].groupby("DUPERSID")[["clin", "ab"]].any()
        p[f"{g}_clin"] = p.DUPERSID.map(c.clin).fillna(False).astype(bool)
        p[f"{g}_ab"] = p.DUPERSID.map(c.ab).fillna(False).astype(bool)
    p["year"] = y
    years.append(p)
d = pd.concat(years, ignore_index=True)
assert d.STRA9624.notna().all() and d.PSU9624.notna().all()
adult = d.AGELAST >= 18
pre, post = d.year.isin(PRE), d.year.isin(POST)

# Taylor-series variance (PSUs with replacement within strata)
psu = d.STRA9624.astype(str) + "_" + d.PSU9624.astype(str)
strata = d.STRA9624.groupby(psu).first()
n_h = strata.value_counts()


def variance(z):
    t = pd.Series(z).groupby(psu.values).sum()
    dev = t - t.groupby(strata[t.index].values).transform("mean")
    h = strata[t.index].values
    return float(((n_h[h].values / (n_h[h].values - 1)) * dev.values ** 2).sum())


def proportion(dom, y):
    """Ratio estimate and its linearized score."""
    w = d.w.values * dom.values
    x = w.sum()
    r = (w * y.values).sum() / x
    return r, w * (y.values - r) / x


rows = []


def add(label, period, est, z):
    se = np.sqrt(variance(z))
    rows.append((label, period, est, est - 1.959964 * se, est + 1.959964 * se))


def compare(label, dom, y):
    r0, z0 = proportion(dom & pre, y)
    r1, z1 = proportion(dom & post, y)
    add(label, "pre", r0, z0)
    add(label, "post", r1, z1)
    add(label, "post-pre", r1 - r0, z1 - z0)
    return r1 - r0, z1 - z0


dc, zc = compare("Cold or URI (J00, J06)", adult & d.cold_clin, d.cold_ab)
compare("Common cold (J00)", adult & d.J00_clin, d.J00_ab)
compare("Acute URI, multiple or unspecified sites (J06)", adult & d.J06_clin, d.J06_ab)
db, zb = compare("Bronchitis (J20, J40)", adult & d.bronch_clin, d.bronch_ab)
compare("Acute bronchitis, J20 only", adult & d.bronch_clin & ~d.J40_clin, d.bronch_ab)
compare("Bronchitis not specified, any J40 record", adult & d.bronch_clin & d.J40_clin, d.bronch_ab)
add("Difference in change, cold or URI minus bronchitis", "post-pre", dc - db, zc - zb)

py = pd.DataFrame(rows, columns=["row", "period", "estimate", "lower", "upper"])
r = pd.read_csv(root / "output" / "table_1.csv")
m = py.merge(r, on=["row", "period"], suffixes=("_python", "_R"))
largest = 0.0
print(f"{'Row':48s} {'period':9s} {'Python':>22s}   {'R':>22s}")
for _, x in m.iterrows():
    f = lambda e, lo, hi: f"{100*e:5.1f} ({100*lo:5.1f} to {100*hi:5.1f})"
    print(f"{x.row[:48]:48s} {x.period:9s} {f(x.estimate_python, x.lower_python, x.upper_python):>22s}   "
          f"{f(x.estimate_R, x.lower_R, x.upper_R):>22s}")
    for k in ("estimate", "lower", "upper"):
        largest = max(largest, abs(x[f"{k}_python"] - x[f"{k}_R"]))
print(f"\nLargest absolute difference between Python and R: {100*largest:.2e} percentage points")
print("Python and R agree." if largest < 1e-8 else "Python and R differ; see the table above.")
