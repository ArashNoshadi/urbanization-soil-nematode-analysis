#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NASI v3 — Reference-condition, validated and auditable Nematode Anthropogenic
Stress Index  (successor of NASI_v2_hierarchical_auditable.py)

WHAT CHANGED vs v2
------------------
1. REFERENCE CONDITION. Scores are now anchored to reference ("Natural") sites
   instead of the whole dataset (which made v2 purely relative and circular).
   Reference rows are scored leave-one-out so they never score against
   themselves. If too few reference rows exist the code falls back to all
   samples and raises a flag.
2. THREE SCORING METHODS (0-100, higher = more hypothesised stress)
     reference_z : 100*Phi(z/z_scale), z = robust distance from reference median
                   (50 = typical reference site; z_scale=2 limits saturation)  [default]
     percentile  : empirical percentile vs reference (saturates at 0/100)
     bounded     : absolute min-max on theoretical bounds (MI 2-5: 2..5, SI: 0..100 ...)
   v2 percentile bug fixed: values outside the reference range are now clipped
   to 0/100 (v2 could return slightly <0 or >100).
3. THIRD / EXTRA DOMAINS: --extra-domain EI:1 (repeatable). Domain = one
   indicator; every domain has equal weight unless weights are given.
4. STRESS CLASSES (5 classes) + class confidence from bootstrap.
5. UNCERTAINTY: reference bootstrap (stratified by Transect, out-of-bag for
   reference rows), Leave-One-Transect-Out (LOTO) rank stability.
6. VALIDATION: Kruskal-Wallis (+epsilon^2), Jonckheere-Terpstra trend
   (permutation), pairwise Mann-Whitney + Cliff's delta (+CI, BH),
   AUC/ROC Natural vs Urban Core (+CI) incl. comparison with single indicators,
   Spearman with Imperv/NDVI (bootstrap CI, partial rho given Transect,
   within-Transect permutation p), Moran's I (if coordinates given).
7. LINEAR GAUGE CHARTS: group gauges, all-sample gauges (with bootstrap CI),
   optional individual gauges with domain sub-gauges.
8. MORE AUDITS: ranges, outliers, saturation, domain redundancy/contribution,
   direction-consistency, automatic flags in the report.
9. ENGINEERING: JSON config (--config), logging, input hash, schema-versioned
   calibration JSON (spec stored inside), --demo data, --selftest, seeds.

DEPENDENCIES: pandas numpy scipy matplotlib openpyxl

EXAMPLES
--------
python NASI_v3.py --input data.xlsx --output NASI_v3_out --bootstrap 1000
python NASI_v3.py --demo --output NASI_demo --bootstrap 300 --sample-gauges
python NASI_v3.py --input data.xlsx --output out --functional-indicator RaoQ --functional-direction 1
python NASI_v3.py --input data.xlsx --output out --extra-domain EI:1 --extra-domain NCR:-1
python NASI_v3.py --input new.xlsx --output out_new --calibration-in out/NASI_v3_calibration.json
python NASI_v3.py --selftest

CAUTION: NASI is a provisional, auditable index. n=32 and two transects limit
inference; same-sample correlations with Imperv/NDVI are consistency checks,
NOT independent validation. FDiv/RaoQ/extra-domain directions are hypotheses.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import platform
import sys
import tempfile
import warnings
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from scipy.stats import kruskal, mannwhitneyu, norm, rankdata, spearmanr  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)
try:  # scipy >= 1.9
    from scipy.stats import ConstantInputWarning
    warnings.filterwarnings("ignore", category=ConstantInputWarning)
except Exception:  # pragma: no cover
    pass

Z_SCALE = 2.0  # divisor of the robust z before the normal CDF (set by --z-scale)
VERSION = "NASI-v3-reference-gauge"
SCHEMA = "3.0"
log = logging.getLogger("NASI")

# =============================================================================
# 1. SETTINGS
# =============================================================================
DEFAULT_INPUT = (r"G:\Paper\Functional Trait Responses of Soil Nematode Communities"
                 r"\data\NSH\Updated_Nematode_Data_with_NSH.xlsx")
DEFAULT_OUTPUT = (r"G:\Paper\Functional Trait Responses of Soil Nematode Communities"
                  r"\data\NASI_v3_Output")

URBAN_COL = "Urbanization"
TRANSECT_COL = "Transect"
URBAN_ORDER = ["Natural", "Peri urban", "Residential", "Urban Core"]
STRUCTURE_COLUMN = "SI"

# Theoretical bounds of RAW indicators (used by method "bounded" and range audit)
DEFAULT_BOUNDS: Dict[str, Tuple[float, float]] = {
    "MI": (1, 5), "MI 2_5": (2, 5), "PPI": (2, 5), "CWM_cp": (1, 5),
    "SI": (0, 100), "BI": (0, 100), "EI": (0, 100), "CI": (0, 100),
    "FDiv": (0, 1), "NCR": (0, 1),
}

NEMATODE_DIAGNOSTICS = [
    "RS", "H", "J", "D", "GS", "MI", "MI 2_5", "PPI", "EFC", "EI", "SI", "BI", "CI",
    "WI", "NCR", "TD", "TH", "TJ", "SRI", "MWM", "DH", "CWM_cp", "RaoQ", "FRic",
    "FEve", "FDiv", "CWM_MF", "PFw", "PMa", "PT", "PB", "PF", "PH", "PO", "PP",
]
TROPHIC_COLS = ["PB", "PF", "PH", "PO", "PP"]
# expected sign of association of a STRESS-oriented score with each reference
ENV_EXPECTED = {"Imperv": +1, "NDVI": -1, "Soil_Moisture": None, "Tempearature": None,
                "Temperature": None, "pH": None, "Organic_C": None,
                "Total_Nitrogen": None, "Density": None, "Veg": None}

CLASS_LABELS = ["Reference-like", "Low", "Moderate", "High", "Severe"]
CLASS_COLORS = ["#2e9e5b", "#a3c93a", "#f2c14e", "#ee7b30", "#c0392b"]
DEFAULT_BREAKS = {"reference_z": [50, 70, 85, 95],  # ~ 0, +1, +2, +3.3 reference SD when z-scale = 2
                  "percentile": [20, 40, 60, 80],
                  "bounded": [20, 40, 60, 80]}
GROUP_COLORS = ["#2a9d8f", "#4c78a8", "#f4a261", "#c0392b", "#8e44ad", "#7f8c8d"]
MARKERS = ["o", "s", "^", "D", "v", "P"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.linewidth": 0.9, "axes.labelsize": 10,
    "axes.titlesize": 11, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "tight",
})


# =============================================================================
# 2. ARGUMENTS
# =============================================================================
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="NASI v3 — reference-condition nematode stress index.")
    p.add_argument("--config", default=None, help="JSON file with any option below (CLI overrides nothing set there unless passed explicitly after).")
    p.add_argument("--input", default=DEFAULT_INPUT)
    p.add_argument("--output", default=DEFAULT_OUTPUT)
    p.add_argument("--sheet", default=0)
    p.add_argument("--id-column", default=None)
    p.add_argument("--mi-column", default="MI 2_5", help="'MI 2_5' (default) or 'MI'. Never both.")
    p.add_argument("--functional-indicator", choices=["FDiv", "RaoQ", "none"], default="FDiv")
    p.add_argument("--functional-direction", type=int, choices=[-1, 1], default=1)
    p.add_argument("--extra-domain", action="append", default=[],
                   help="Extra Extended domain 'COLUMN:DIRECTION' (+1/-1), repeatable. Direction is an a-priori hypothesis.")
    p.add_argument("--method", choices=["reference_z", "percentile", "bounded"], default="reference_z")
    p.add_argument("--z-scale", type=float, default=2.0,
                   help="reference_z only: z is divided by this before the normal CDF (2 => +1/+2/+3 SD above the reference median score ~69/84/93; reduces ceiling saturation).")
    p.add_argument("--reference-column", default=URBAN_COL)
    p.add_argument("--reference-values", default="Natural", help="Comma-separated values defining reference sites.")
    p.add_argument("--min-reference-n", type=int, default=6)
    p.add_argument("--core-weights", default="0.5,0.5", help="Maturity,Structure weights.")
    p.add_argument("--bounds", default=None, help='JSON, e.g. \'{"SI":[0,100]}\' overriding raw-indicator bounds.')
    p.add_argument("--class-breaks", default=None, help="4 comma-separated breaks on the 0-100 scale.")
    p.add_argument("--bootstrap", type=int, default=1000)
    p.add_argument("--permutations", type=int, default=4999)
    p.add_argument("--contrast-low", default="Natural")
    p.add_argument("--contrast-high", default="Urban Core")
    p.add_argument("--x-column", default=None, help="Longitude/easting column (Moran's I).")
    p.add_argument("--y-column", default=None, help="Latitude/northing column (Moran's I).")
    p.add_argument("--calibration-in", default=None)
    p.add_argument("--formats", default="png,pdf", help="Figure formats, comma-separated (png,pdf,svg).")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--sample-gauges", action="store_true", help="Also write one gauge PNG per sample.")
    p.add_argument("--seed", type=int, default=20261208)
    p.add_argument("--demo", action="store_true", help="Run on synthetic demonstration data.")
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--verbose", action="store_true")
    return p


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config")
    known, _ = pre.parse_known_args(argv)
    parser = build_parser()
    if known.config:
        cfg = json.loads(Path(known.config).read_text(encoding="utf-8"))
        parser.set_defaults(**{k.replace("-", "_"): v for k, v in cfg.items()})
    return parser.parse_args(argv)


# =============================================================================
# 3. UTILITIES
# =============================================================================
def norm_key(x: Any) -> str:
    return "".join(ch for ch in str(x).strip().lower() if ch.isalnum())


def resolve_column(df: pd.DataFrame, wanted: str, aliases: Sequence[str] = ()) -> Optional[str]:
    lookup = {norm_key(c): c for c in df.columns}
    for cand in [wanted, *aliases]:
        if norm_key(cand) in lookup:
            return lookup[norm_key(cand)]
    return None


def num(s: Any) -> pd.Series:
    return pd.to_numeric(pd.Series(s) if not isinstance(s, pd.Series) else s, errors="coerce")


def safe_spearman(x: Any, y: Any) -> Tuple[float, float, int]:
    d = pd.concat([num(x).reset_index(drop=True), num(y).reset_index(drop=True)], axis=1).dropna()
    if len(d) < 3 or d.iloc[:, 0].nunique() < 2 or d.iloc[:, 1].nunique() < 2:
        return np.nan, np.nan, len(d)
    r, p = spearmanr(d.iloc[:, 0], d.iloc[:, 1])
    return float(r), float(p), len(d)


def bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    p = np.asarray(p_values, float)
    out = np.full(p.shape, np.nan)
    v = np.isfinite(p)
    if not v.any():
        return out
    pv = p[v]
    order = np.argsort(pv)
    adj = np.minimum.accumulate((pv[order] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
    res = np.empty_like(adj)
    res[order] = np.clip(adj, 0, 1)
    out[v] = res
    return out


def auc_score(neg: Any, pos: Any) -> float:
    """P(pos > neg) + 0.5 P(tie) (Mann-Whitney AUC)."""
    a = np.asarray(neg, float); b = np.asarray(pos, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if a.size == 0 or b.size == 0:
        return np.nan
    r = rankdata(np.concatenate([a, b]))
    return float((r[a.size:].sum() - b.size * (b.size + 1) / 2) / (a.size * b.size))


def boot_ci(fn, rng, arrays: Sequence[np.ndarray], n_boot: int) -> Tuple[float, float]:
    """Percentile bootstrap CI of fn(*resampled arrays); arrays resampled independently."""
    if n_boot <= 0 or any(len(a) < 2 for a in arrays):
        return np.nan, np.nan
    vals = []
    for _ in range(n_boot):
        vals.append(fn(*[a[rng.integers(0, len(a), len(a))] for a in arrays]))
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    if vals.size < 10:
        return np.nan, np.nan
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def normalized_urbanization(v: Any) -> Any:
    if pd.isna(v):
        return np.nan
    s = " ".join(str(v).strip().lower().replace("-", " ").replace("_", " ").split())
    m = {"natural": "Natural", "peri urban": "Peri urban", "periurban": "Peri urban",
         "residential": "Residential", "urban core": "Urban Core", "urbancore": "Urban Core"}
    return m.get(s, str(v).strip())


def ordered_cats(series: pd.Series) -> List[str]:
    obs = [str(x) for x in series.dropna().unique()]
    return [x for x in URBAN_ORDER if x in obs] + sorted(x for x in obs if x not in URBAN_ORDER)


def group_style(cats: Sequence[str]) -> Dict[str, str]:
    return {c: GROUP_COLORS[i % len(GROUP_COLORS)] for i, c in enumerate(cats)}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify(score: Any, breaks: Sequence[float]) -> np.ndarray:
    s = np.asarray(score, float)
    out = np.full(s.shape, "NA", dtype=object)
    v = np.isfinite(s)
    out[v] = np.asarray(CLASS_LABELS, dtype=object)[np.digitize(s[v], breaks)]
    return out


# =============================================================================
# 4. DATA LOADING / DEMO / AUDIT
# =============================================================================
def load_input(path: Path, sheet: Any) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    if path.suffix.lower() in (".csv", ".txt"):
        df = pd.read_csv(path)
    else:
        sh = int(sheet) if str(sheet).isdigit() else sheet
        df = pd.read_excel(path, sheet_name=sh)
    df.columns = [str(c).strip().replace("\n", " ") for c in df.columns]
    if df.columns.duplicated().any():
        raise ValueError(f"Duplicate column names: {df.columns[df.columns.duplicated()].tolist()}")
    if URBAN_COL in df.columns:
        df[URBAN_COL] = df[URBAN_COL].map(normalized_urbanization)
    return df


def make_demo(n_per: int = 4, seed: int = 1) -> pd.DataFrame:
    """Synthetic data with a built-in urban gradient (for testing only)."""
    rng = np.random.default_rng(seed)
    rows = []
    for t, t_name in enumerate(["T1", "T2"]):
        for k, cat in enumerate(URBAN_ORDER):
            for _ in range(n_per):
                imp = max(0.0, [3, 18, 45, 80][k] + rng.normal(0, 5))
                prop = rng.dirichlet([6 - k, 3, 2 + k, 2, 1 + k])
                rows.append({
                    "Transect": t_name, "Urbanization": cat, "Imperv": imp,
                    "NDVI": 0.75 - 0.0055 * imp + rng.normal(0, 0.04),
                    "MI": 3.1 - 0.012 * imp + rng.normal(0, 0.15),
                    "MI 2_5": 3.5 - 0.014 * imp + rng.normal(0, 0.18),
                    "SI": 72 - 0.45 * imp + rng.normal(0, 7),
                    "BI": 28 + 0.30 * imp + rng.normal(0, 6),
                    "EI": 45 + 0.20 * imp + rng.normal(0, 8),
                    "CI": 30 - 0.10 * imp + rng.normal(0, 6),
                    "CWM_cp": 2.9 - 0.01 * imp + rng.normal(0, 0.12),
                    "RaoQ": 1.2 + rng.normal(0, 0.2) - 0.004 * imp,
                    "FDiv": 0.55 + 0.0012 * imp + rng.normal(0, 0.05),
                    "NCR": np.clip(0.5 + 0.003 * imp + rng.normal(0, 0.08), 0, 1),
                    "PB": prop[0], "PF": prop[1], "PH": prop[2], "PO": prop[3], "PP": prop[4],
                    "Soil_Moisture": 22 - 0.1 * imp + rng.normal(0, 3),
                    "lon": 28.90 + 0.01 * k + 0.05 * t + rng.normal(0, 0.003),
                    "lat": 41.00 + 0.01 * k + rng.normal(0, 0.003),
                })
    df = pd.DataFrame(rows)
    df["SI"] = df["SI"].clip(0, 100); df["BI"] = df["BI"].clip(0, 100)
    df["EI"] = df["EI"].clip(0, 100); df["CI"] = df["CI"].clip(0, 100)
    return df


def build_input_audit(df: pd.DataFrame, spec_cols: Sequence[str]) -> Dict[str, pd.DataFrame]:
    feats = [c for c in dict.fromkeys(NEMATODE_DIAGNOSTICS) if c in df.columns]
    numdf = df[feats].apply(pd.to_numeric, errors="coerce") if feats else pd.DataFrame(index=df.index)
    col_rows, rng_rows, out_rows = [], [], []
    id_lab = df["NASI_Label"] if "NASI_Label" in df.columns else df.index.astype(str)
    for c in feats:
        s = numdf[c]
        col_rows.append({"Column": c, "Non_missing_n": int(s.notna().sum()), "Missing_n": int(s.isna().sum()),
                         "Missing_percent": float(s.isna().mean() * 100), "Unique_values": int(s.nunique()),
                         "Minimum": s.min(), "Maximum": s.max(), "Used_in_NASI": c in spec_cols})
        if c in DEFAULT_BOUNDS:
            lo, hi = DEFAULT_BOUNDS[c]
            rng_rows.append({"Column": c, "Expected_min": lo, "Expected_max": hi,
                             "N_below": int((s < lo - 1e-9).sum()), "N_above": int((s > hi + 1e-9).sum()),
                             "Flag": "OUT_OF_RANGE" if ((s < lo - 1e-9) | (s > hi + 1e-9)).any() else "OK"})
        x = s.dropna()
        if len(x) >= 8 and x.nunique() > 3:
            med = x.median(); mad = 1.4826 * (x - med).abs().median()
            if mad > 0:
                mz = 0.6745 * (s - med) / (mad * 0.6745)
                for i in np.where(mz.abs() > 3.5)[0]:
                    out_rows.append({"Sample": str(id_lab[i]), "Column": c, "Value": s.iloc[i],
                                     "Robust_z": float(mz.iloc[i]), "Flag": "OUTLIER_|z|>3.5"})
    pair_rows = []
    cols = list(numdf.columns)
    for i, j in combinations(range(len(cols)), 2):
        r, p, n = safe_spearman(numdf[cols[i]], numdf[cols[j]])
        if np.isfinite(r):
            pair_rows.append({"Variable_1": cols[i], "Variable_2": cols[j], "N": n,
                              "Spearman_rho": r, "Spearman_p": p,
                              "Potential_redundancy_flag": abs(r) >= 0.90})
    pair = pd.DataFrame(pair_rows)
    if not pair.empty:
        pair = pair.sort_values("Spearman_rho", key=lambda s: -s.abs())

    frows = []
    if {"SI", "BI"} <= set(df.columns):
        d = pd.concat([num(df["SI"]), num(df["BI"])], axis=1).dropna()
        if len(d):
            dev = float(np.max(np.abs(d.iloc[:, 0] + d.iloc[:, 1] - 100)))
            frows.append({"Check": "SI_plus_BI_equals_100", "N": len(d), "Value": dev,
                          "Flag": "CRITICAL_REVIEW" if dev < 1e-6 else ("POSSIBLE_RELATION" if dev < 0.5 else "No_exact_complement"),
                          "Interpretation": "Exact complement => SI and BI are not independent; verify formulas from raw guild abundances."})
    if all(c in df.columns for c in TROPHIC_COLS):
        t = df[TROPHIC_COLS].apply(pd.to_numeric, errors="coerce").dropna()
        if len(t):
            dev = float(np.max(np.abs(t.sum(axis=1) - 1)))
            frows.append({"Check": "PB_PF_PH_PO_PP_sum_to_one", "N": len(t), "Value": dev,
                          "Flag": "COMPOSITIONAL_DATA" if dev <= 0.02 else "REVIEW_UNITS",
                          "Interpretation": "Compositional; do not add all as independent indicators."})
    for a, b, lab in [("MI", "MI 2_5", "MI_vs_MI2_5"), ("MI 2_5", "CWM_cp", "MI2_5_vs_CWM_cp"), ("SI", "EI", "SI_vs_EI")]:
        if a in df.columns and b in df.columns:
            r, p, n = safe_spearman(df[a], df[b])
            frows.append({"Check": lab, "N": n, "Value": r,
                          "Flag": "STRONG_OVERLAP" if np.isfinite(r) and abs(r) >= 0.7 else "moderate/weak",
                          "Interpretation": "Spearman rho; strong overlap => do not use both as separate domains."})
    return {"Column_audit": pd.DataFrame(col_rows), "Pair_audit": pair,
            "Formula_audit": pd.DataFrame(frows), "Range_audit": pd.DataFrame(rng_rows),
            "Outlier_audit": pd.DataFrame(out_rows)}


# =============================================================================
# 5. SCORING ENGINE
# =============================================================================
Spec = List[Tuple[str, str, int]]  # (domain, column, direction)


def fit_params(ref: Any, method: str, bounds: Optional[Tuple[float, float]]) -> Dict[str, Any]:
    if method == "bounded":
        if bounds is None or not bounds[1] > bounds[0]:
            raise ValueError("Invalid bounds for bounded scoring.")
        return {"method": "bounded", "lo": float(bounds[0]), "hi": float(bounds[1])}
    r = np.asarray(ref, float)
    r = r[np.isfinite(r)]
    if r.size < 3:
        raise ValueError("Reference has fewer than 3 finite values.")
    if method == "percentile":
        if np.ptp(r) == 0:
            raise ValueError("Reference has no variation.")
        return {"method": "percentile", "ref": np.sort(r).tolist()}
    if method == "reference_z":
        med = float(np.median(r))
        mad = 1.4826 * float(np.median(np.abs(r - med)))
        sd = float(np.std(r, ddof=1))
        scale = max(mad, 0.5 * sd)  # floor protects against tiny-MAD with small n
        if not scale > 0:
            raise ValueError("Reference has no variation.")
        return {"method": "reference_z", "median": med, "scale": scale, "z_scale": Z_SCALE}
    raise ValueError(f"Unknown method {method}")


def apply_params(x: Any, p: Dict[str, Any]) -> np.ndarray:
    x = np.asarray(x, float)
    out = np.full(x.shape, np.nan)
    v = np.isfinite(x)
    m = p["method"]
    if m == "percentile":
        ref = np.asarray(p["ref"], float)
        left = np.searchsorted(ref, x[v], "left"); right = np.searchsorted(ref, x[v], "right")
        out[v] = np.clip(100 * ((left + 1.0 + right) / 2 - 1) / (ref.size - 1), 0, 100)
    elif m == "reference_z":
        out[v] = 100 * norm.cdf((x[v] - p["median"]) / (p["scale"] * p.get("z_scale", 1.0)))
    elif m == "bounded":
        out[v] = np.clip(100 * (x[v] - p["lo"]) / (p["hi"] - p["lo"]), 0, 100)
    return out


def oriented_bounds(col: str, d: int, df: pd.DataFrame, user: Dict[str, Any]) -> Tuple[float, float]:
    b = user.get(col) or DEFAULT_BOUNDS.get(col)
    if b is None:
        x = num(df[col]).dropna()
        b = (float(x.min()), float(x.max()))
        log.warning("No theoretical bounds for %s; using observed range for 'bounded'.", col)
    lo, hi = float(b[0]), float(b[1])
    return (lo, hi) if d == 1 else (-hi, -lo)


def score_spec(df: pd.DataFrame, spec: Spec, method: str, ref_mask: np.ndarray,
               user_bounds: Dict[str, Any], loo: bool = True,
               frozen: Optional[Dict[str, Any]] = None) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    out = pd.DataFrame(index=df.index)
    params: Dict[str, Any] = {}
    for dom, col, d in spec:
        if col not in df.columns:
            raise ValueError(f"Required column {col!r} is missing.")
        if d not in (-1, 1):
            raise ValueError(f"Direction of {col} must be +1/-1.")
        x = d * num(df[col]).to_numpy(float)
        if frozen is not None:
            rec = frozen["components"][col]
            if int(rec["direction"]) != d:
                raise ValueError(f"Direction mismatch for {col}.")
            p = rec["params"]; s = apply_params(x, p)
        else:
            rm = ref_mask & np.isfinite(x)
            b = oriented_bounds(col, d, df, user_bounds) if method == "bounded" else None
            p = fit_params(x[rm], method, b)
            s = apply_params(x, p)
            if loo and method != "bounded":
                for i in np.where(rm)[0]:
                    m2 = rm.copy(); m2[i] = False
                    try:
                        s[i] = apply_params(x[[i]], fit_params(x[m2], method, None))[0]
                    except ValueError:
                        pass
        out[f"Domain_{dom}"] = s
        params[col] = {"direction": d, "domain": dom, "params": p}
    return out, params


def aggregate(dom: pd.DataFrame, weights: Sequence[float]) -> pd.Series:
    w = np.asarray(weights, float); w = w / w.sum()
    return pd.Series((dom.to_numpy() * w).sum(axis=1), index=dom.index)  # NaN propagates


def build_index(df: pd.DataFrame, spec: Spec, method: str, ref_mask: np.ndarray,
                user_bounds: Dict[str, Any], weights: Optional[Sequence[float]] = None,
                loo: bool = True, frozen: Optional[Dict[str, Any]] = None):
    w = list(weights) if weights is not None else [1.0] * len(spec)
    dom, params = score_spec(df, spec, method, ref_mask, user_bounds, loo, frozen)
    return aggregate(dom, w), dom, params


def make_reference_mask(df: pd.DataFrame, col: str, values: Sequence[str], min_n: int,
                        flags: List[str]) -> Tuple[np.ndarray, str]:
    allm = np.ones(len(df), bool)
    if col not in df.columns:
        flags.append(f"Reference column {col!r} not found; ALL samples used as reference (relative, circular scoring).")
        return allm, "ALL_SAMPLES"
    vals = [v.strip().lower() for v in values]
    m = df[col].astype(str).str.strip().str.lower().isin(vals).to_numpy()
    if m.sum() < min_n:
        flags.append(f"Only {int(m.sum())} reference rows (<{min_n}); ALL samples used as reference.")
        return allm, "ALL_SAMPLES"
    if m.sum() < 8:
        flags.append(f"Small reference set (n={int(m.sum())}); reference-based parameters are uncertain (see bootstrap).")
    return m, f"{col} in {list(values)}"


# =============================================================================
# 6. UNCERTAINTY: BOOTSTRAP AND LEAVE-ONE-TRANSECT-OUT
# =============================================================================
def bootstrap_index(df, spec, method, ref_mask, user_bounds, weights, n_boot, rng,
                    breaks, strata_col=TRANSECT_COL):
    if n_boot <= 0 or method == "bounded":
        return None, None
    n = len(df)
    ref_idx = np.where(ref_mask)[0]
    if strata_col in df.columns and df[strata_col].nunique(dropna=True) >= 2:
        sv = df[strata_col].to_numpy()
        groups = [ref_idx[sv[ref_idx] == g] for g in pd.unique(sv[ref_idx]) if pd.notna(g)]
    else:
        groups = [ref_idx]
    groups = [g for g in groups if len(g)]
    oriented = {c: d * num(df[c]).to_numpy(float) for _, c, d in spec}
    w = np.asarray(weights if weights is not None else [1.0] * len(spec), float); w = w / w.sum()
    scores = np.full((n_boot, n), np.nan)
    for b in range(n_boot):
        samp = np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])
        inbag = np.zeros(n, bool); inbag[samp] = True
        cols = []
        try:
            for _, c, _d in spec:
                x = oriented[c]
                cols.append(apply_params(x, fit_params(x[samp], method, None)))
        except ValueError:
            continue
        s = (np.vstack(cols).T * w).sum(axis=1)
        s[inbag & ref_mask] = np.nan  # out-of-bag logic for reference rows
        scores[b] = s
    point, _, _ = build_index(df, spec, method, ref_mask, user_bounds, weights)
    summ = pd.DataFrame(index=df.index)
    summ["Boot_Median"] = np.nanmedian(scores, axis=0)
    summ["Boot_CI_low"] = np.nanpercentile(scores, 2.5, axis=0)
    summ["Boot_CI_high"] = np.nanpercentile(scores, 97.5, axis=0)
    summ["Boot_IQR"] = np.nanpercentile(scores, 75, axis=0) - np.nanpercentile(scores, 25, axis=0)
    summ["Boot_N_valid"] = np.isfinite(scores).sum(axis=0)
    cls = np.full(scores.shape, -1)
    v = np.isfinite(scores)
    cls[v] = np.digitize(scores[v], breaks)
    modal, conf = [], []
    for j in range(n):
        c = cls[:, j][cls[:, j] >= 0]
        if c.size == 0:
            modal.append("NA"); conf.append(np.nan)
        else:
            cnt = np.bincount(c, minlength=len(CLASS_LABELS))
            modal.append(CLASS_LABELS[int(cnt.argmax())]); conf.append(float(cnt.max() / c.size))
    summ["Boot_Modal_class"] = modal
    summ["Class_confidence"] = conf
    pt = point.to_numpy()
    rhos = []
    for b in range(n_boot):
        m = np.isfinite(scores[b]) & np.isfinite(pt)
        if m.sum() >= 5:
            rhos.append(np.corrcoef(rankdata(scores[b][m]), rankdata(pt[m]))[0, 1])
    rhos = np.asarray(rhos)
    stab = pd.DataFrame([
        {"Metric": "Replicates_requested", "Value": n_boot},
        {"Metric": "Replicates_valid", "Value": int(rhos.size)},
        {"Metric": "Median_rank_stability_rho", "Value": float(np.median(rhos)) if rhos.size else np.nan},
        {"Metric": "P2.5_rank_stability_rho", "Value": float(np.percentile(rhos, 2.5)) if rhos.size else np.nan},
        {"Metric": "Median_CI_width", "Value": float(np.nanmedian(summ["Boot_CI_high"] - summ["Boot_CI_low"]))},
        {"Metric": "Median_class_confidence", "Value": float(np.nanmedian(conf))},
        {"Metric": "Design", "Value": f"reference bootstrap stratified by {strata_col}; reference rows scored out-of-bag"},
    ])
    return summ, stab


def leave_one_group_out(df, spec, method, ref_mask, user_bounds, weights, primary, breaks,
                        group_col=TRANSECT_COL):
    if method == "bounded" or group_col not in df.columns or df[group_col].nunique(dropna=True) < 2:
        return None, None
    held = pd.Series(np.nan, index=df.index)
    rows = []
    for g in df[group_col].dropna().unique():
        test = (df[group_col] == g).to_numpy()
        rm = ref_mask & ~test
        if rm.sum() < 3:
            rows.append({"Held_out": g, "N_test": int(test.sum()), "N_reference_used": int(rm.sum()),
                         "Status": "Skipped (<3 reference rows left)"})
            continue
        s, _, _ = build_index(df, spec, method, rm, user_bounds, weights, loo=False)
        held[test] = s[test]
        r, _, n = safe_spearman(s[test], primary[test])
        rows.append({"Held_out": g, "N_test": int(test.sum()), "N_reference_used": int(rm.sum()),
                     "Spearman_with_full": r,
                     "Mean_abs_score_diff": float(np.nanmean(np.abs(s[test] - primary[test]))),
                     "Class_agreement": float(np.mean(classify(s[test], breaks) == classify(primary[test], breaks))),
                     "Status": "Completed"})
    r_all, _, n_all = safe_spearman(held, primary)
    rows.append({"Held_out": "ALL_FOLDS_POOLED", "N_test": n_all, "Spearman_with_full": r_all,
                 "Mean_abs_score_diff": float(np.nanmean(np.abs(held - primary))),
                 "Class_agreement": float(np.mean((classify(held, breaks) == classify(primary.to_numpy(), breaks))[held.notna().to_numpy()])),
                 "Status": "Completed"})
    return held, pd.DataFrame(rows)


# =============================================================================
# 7. SENSITIVITY
# =============================================================================
def run_sensitivity(df, ctx) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    mi, si = ctx["mi_col"], ctx["si_col"]
    core = ctx["core_spec"]; ext = ctx.get("ext_spec"); m0 = ctx["method"]; rm = ctx["ref_mask"]
    ub = ctx["bounds"]; wc = ctx["core_w"]; allm = np.ones(len(df), bool)
    S: List[Tuple[str, Spec, str, np.ndarray, Optional[List[float]], str]] = []
    S.append(("Core_primary", core, m0, rm, wc, "Core_primary"))
    for m in ["reference_z", "percentile", "bounded"]:
        if m != m0:
            S.append((f"Core_method_{m}", core, m, rm, wc, "Core_primary"))
    if not rm.all():
        S.append(("Core_reference_all_samples", core, m0, allm, wc, "Core_primary"))
    alt = "MI" if mi == "MI 2_5" else "MI 2_5"
    if alt in df.columns:
        S.append((f"Core_maturity_{alt.replace(' ', '')}", [("Maturity", alt, -1), ("Structure", si, -1)], m0, rm, wc, "Core_primary"))
    if "CWM_cp" in df.columns:
        S.append(("Core_maturity_CWM_cp", [("Maturity", "CWM_cp", -1), ("Structure", si, -1)], m0, rm, wc, "Core_primary"))
    if "BI" in df.columns:
        S.append(("Core_BI_substitution_diagnostic", [("Maturity", mi, -1), ("Structure", "BI", +1)], m0, rm, wc, "Core_primary"))
    S.append(("Core_weights_60_40", core, m0, rm, [0.6, 0.4], "Core_primary"))
    S.append(("Core_weights_40_60", core, m0, rm, [0.4, 0.6], "Core_primary"))
    if ext:
        S.append(("Extended_primary", ext, m0, rm, None, "Extended_primary"))
        for fc in ["FDiv", "RaoQ"]:
            if fc in df.columns:
                for d, tag in [(1, "pos"), (-1, "neg")]:
                    sp = core + [("Functional", fc, d)]
                    if sp != ext:
                        S.append((f"Extended_{fc}_{tag}", sp, m0, rm, None, "Extended_primary"))
        for k in range(len(ext)):
            S.append((f"Extended_drop_{ext[k][0]}", ext[:k] + ext[k + 1:], m0, rm, None, "Extended_primary"))
    scores = pd.DataFrame(index=df.index); rows = []
    for name, sp, m, mask, w, base in S:
        try:
            s, _, _ = build_index(df, sp, m, mask, ub, w)
            scores[name] = s
        except Exception as exc:  # optional scenarios must never stop the run
            rows.append({"Scenario": name, "Baseline": base, "Status": f"Skipped: {exc}"})
            continue
        rows.append({"Scenario": name, "Baseline": base, "Method": m,
                     "Components": "; ".join(f"{c} ({d:+d})" for _, c, d in sp), "N_complete": int(s.notna().sum()),
                     "Status": "Completed"})
    summ = pd.DataFrame(rows)
    for i, r in summ.iterrows():
        if r["Status"] != "Completed" or r["Scenario"] not in scores or r["Baseline"] not in scores:
            continue
        a, b = scores[r["Scenario"]], scores[r["Baseline"]]
        ok = a.notna() & b.notna()
        if ok.sum() < 3:
            continue
        ra, rb = rankdata(a[ok]), rankdata(b[ok])
        summ.loc[i, "Spearman_with_baseline"] = float(np.corrcoef(ra, rb)[0, 1])
        summ.loc[i, "Mean_abs_rank_shift"] = float(np.mean(np.abs(ra - rb)))
        summ.loc[i, "Max_abs_rank_shift"] = float(np.max(np.abs(ra - rb)))
    mat = scores.corr(method="spearman").reset_index(names="Scenario")
    return scores, summ, mat


# =============================================================================
# 8. VALIDATION STATISTICS
# =============================================================================
def jonckheere(arrays: List[np.ndarray], n_perm: int, rng) -> Tuple[float, float, float]:
    sizes = [len(a) for a in arrays]
    allv = np.concatenate(arrays)

    def stat(v):
        parts = np.split(v, np.cumsum(sizes)[:-1]); t = 0.0
        for i, j in combinations(range(len(parts)), 2):
            a, b = parts[i][:, None], parts[j][None, :]
            t += (b > a).sum() + 0.5 * (b == a).sum()
        return t

    obs = stat(allv)
    perm = np.array([stat(rng.permutation(allv)) for _ in range(n_perm)])
    p_up = (1 + (perm >= obs).sum()) / (n_perm + 1); p_lo = (1 + (perm <= obs).sum()) / (n_perm + 1)
    return float(obs), float(p_up), float(min(1.0, 2 * min(p_up, p_lo)))


def group_tests(df, score, gcol, n_perm, n_boot, rng) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if gcol not in df.columns or score not in df.columns:
        return pd.DataFrame(), pd.DataFrame()
    d = df[[gcol, score]].dropna()
    cats = [c for c in (ordered_cats(d[gcol]) if gcol == URBAN_COL else sorted(d[gcol].astype(str).unique()))]
    arrs = [d.loc[d[gcol].astype(str) == c, score].to_numpy(float) for c in cats]
    if len(cats) < 2 or any(len(a) < 2 for a in arrs):
        return pd.DataFrame(), pd.DataFrame()
    n, k = len(d), len(cats)
    row = {"Index": score, "Grouping": gcol, "N": n, "K_groups": k}
    try:
        H, p = kruskal(*arrs)
        row.update({"Kruskal_H": float(H), "Kruskal_p": float(p), "Epsilon_squared": float((H - k + 1) / (n - k))})
    except ValueError:
        pass
    if gcol == URBAN_COL:
        jt, pu, p2 = jonckheere(arrs, n_perm, rng)
        row.update({"JT_statistic": jt, "JT_p_increasing_trend": pu, "JT_p_two_sided": p2})
        rank = d[gcol].map({c: i for i, c in enumerate(cats)})
        r, p, _ = safe_spearman(d[score], rank)
        row.update({"Spearman_rho_ordinal": r, "Spearman_p_ordinal": p})
    pw = []
    for (i, a), (j, b) in combinations(list(enumerate(arrs)), 2):
        try:
            u_p = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
        except ValueError:
            u_p = np.nan
        auc = auc_score(a, b)
        lo, hi = boot_ci(lambda x, y: 2 * auc_score(x, y) - 1, rng, [a, b], min(n_boot, 1000))
        pw.append({"Index": score, "Grouping": gcol, "Group_A": cats[i], "Group_B": cats[j],
                   "N_A": len(a), "N_B": len(b), "Median_A": float(np.median(a)), "Median_B": float(np.median(b)),
                   "MWU_p": u_p, "Cliffs_delta_B_vs_A": 2 * auc - 1, "Delta_CI_low": lo, "Delta_CI_high": hi})
    pwd = pd.DataFrame(pw)
    if not pwd.empty:
        pwd["MWU_p_BH"] = bh_adjust(pwd["MWU_p"].to_numpy())
    return pd.DataFrame([row]), pwd


def contrasts(df, args) -> List[Tuple[str, np.ndarray, np.ndarray]]:
    if URBAN_COL not in df.columns:
        return []
    u = df[URBAN_COL].astype(str)
    out = []
    lo, hi = args.contrast_low, args.contrast_high
    if (u == lo).any() and (u == hi).any():
        out.append((f"{lo} vs {hi}", (u == lo).to_numpy(), (u == hi).to_numpy()))
    if (u == lo).any() and (u != lo).any():
        out.append((f"{lo} vs all other", (u == lo).to_numpy(), ((u != lo) & df[URBAN_COL].notna()).to_numpy()))
    return out


def auc_tables(df, score_cols, raw_specs: Dict[str, int], cons, n_boot, rng) -> Tuple[pd.DataFrame, pd.DataFrame]:
    rows, rows2 = [], []
    for cname, neg, pos in cons:
        for sc in score_cols:
            if sc not in df.columns:
                continue
            a, b = df.loc[neg, sc].to_numpy(float), df.loc[pos, sc].to_numpy(float)
            auc = auc_score(a, b)
            lo, hi = boot_ci(auc_score, rng, [a[np.isfinite(a)], b[np.isfinite(b)]], n_boot)
            rows.append({"Contrast": cname, "Score": sc, "N_neg": int(np.isfinite(a).sum()), "N_pos": int(np.isfinite(b).sum()),
                         "AUC": auc, "AUC_CI_low": lo, "AUC_CI_high": hi,
                         "CI_excludes_0.5": bool(np.isfinite(lo) and (lo > 0.5 or hi < 0.5))})
        for col in dict.fromkeys(NEMATODE_DIAGNOSTICS):
            if col not in df.columns:
                continue
            x = num(df[col]).to_numpy(float)
            a, b = x[neg], x[pos]
            auc = auc_score(a, b)
            if not np.isfinite(auc):
                continue
            d = raw_specs.get(col)
            rows2.append({"Contrast": cname, "Indicator": col, "AUC_raw_higher_value_higher_stress_group": auc,
                          "AUC_best_direction_posthoc": max(auc, 1 - auc),
                          "Prespecified_direction": d if d is not None else "none (diagnostic)",
                          "AUC_prespecified": (auc if d == 1 else 1 - auc) if d is not None else np.nan})
    return pd.DataFrame(rows), pd.DataFrame(rows2)


def spearman_block_perm(x, y, blocks, n_perm, rng) -> Tuple[float, float, float]:
    d = pd.DataFrame({"x": num(x).to_numpy(), "y": num(y).to_numpy(), "b": np.asarray(blocks, object)}).dropna()
    if len(d) < 5 or d.x.nunique() < 2 or d.y.nunique() < 2:
        return np.nan, np.nan, np.nan
    rx, ry = rankdata(d.x), rankdata(d.y)
    bl = d.b.to_numpy()
    idxs = [np.where(bl == g)[0] for g in pd.unique(bl)]
    rho = float(np.corrcoef(rx, ry)[0, 1])
    xc = rx - rx.mean(); yc0 = ry - ry.mean()
    den = np.sqrt((xc ** 2).sum() * (yc0 ** 2).sum())
    cnt = 0
    for _ in range(n_perm):
        yp = ry.copy()
        for ix in idxs:
            yp[ix] = rng.permutation(ry[ix])
        cnt += abs(((yp - yp.mean()) * xc).sum() / den) >= abs(rho) - 1e-12
    px = rx.copy(); py = ry.copy()
    for ix in idxs:  # partial rho: remove block means from ranks
        px[ix] -= px[ix].mean(); py[ix] -= py[ix].mean()
    partial = float(np.corrcoef(px, py)[0, 1]) if len(idxs) > 1 else rho
    return partial, float((1 + cnt) / (n_perm + 1)), rho


def environmental_checks(df, index_cols, n_perm, n_boot, rng) -> pd.DataFrame:
    rows = []
    blocks = df[TRANSECT_COL] if TRANSECT_COL in df.columns else pd.Series(["all"] * len(df))
    for ic in index_cols:
        for ec, exp in ENV_EXPECTED.items():
            if ec not in df.columns or ic not in df.columns:
                continue
            r, p, n = safe_spearman(df[ic], df[ec])
            d = pd.concat([num(df[ic]), num(df[ec])], axis=1).dropna().to_numpy()
            lo, hi = np.nan, np.nan
            if len(d) >= 5 and n_boot > 0:
                vals = []
                for _ in range(min(n_boot, 1000)):
                    ix = rng.integers(0, len(d), len(d))
                    if np.unique(d[ix, 0]).size > 1 and np.unique(d[ix, 1]).size > 1:
                        vals.append(np.corrcoef(rankdata(d[ix, 0]), rankdata(d[ix, 1]))[0, 1])
                if len(vals) > 10:
                    lo, hi = float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))
            partial, pperm, _ = spearman_block_perm(df[ic], df[ec], blocks, n_perm, rng)
            rows.append({"Index": ic, "Environmental_variable": ec, "N_pairwise": n, "Spearman_rho": r,
                         "Spearman_p": p, "Rho_CI_low": lo, "Rho_CI_high": hi,
                         "Partial_rho_given_Transect": partial, "Within_Transect_perm_p": pperm,
                         "Expected_sign_for_stress": exp if exp else "none",
                         "Consistent_with_expectation": (bool(np.sign(r) == exp) if exp and np.isfinite(r) else np.nan),
                         "Used_to_build_index": False,
                         "Note": "Same-sample consistency check; NOT independent validation."})
    out = pd.DataFrame(rows)
    if not out.empty:
        out["Spearman_p_BH"] = bh_adjust(out["Spearman_p"].to_numpy())
        out["Within_Transect_perm_p_BH"] = bh_adjust(out["Within_Transect_perm_p"].to_numpy())
    return out


def direction_audit(df, spec: Spec) -> pd.DataFrame:
    rows = []
    for dom, col, d in spec:
        o = d * num(df[col])
        for ref, exp in [("Imperv", +1), ("NDVI", -1), (URBAN_COL, +1)]:
            if ref not in df.columns:
                continue
            if ref == URBAN_COL:
                cats = ordered_cats(df[ref]); t = df[ref].map({c: i for i, c in enumerate(cats)})
            else:
                t = num(df[ref])
            r, p, n = safe_spearman(o, t)
            rows.append({"Domain": dom, "Component": col, "Direction": d, "Reference": ref, "N": n,
                         "Spearman_rho_oriented": r, "P": p, "Expected_sign": exp,
                         "Consistent": bool(np.sign(r) == exp) if np.isfinite(r) else np.nan,
                         "Used_to_set_direction": False})
    return pd.DataFrame(rows)


def morans_i(values, xy, n_perm, rng) -> Tuple[float, float, float]:
    v = np.asarray(values, float); ok = np.isfinite(v) & np.isfinite(xy).all(axis=1)
    v, xy = v[ok], xy[ok]; n = len(v)
    if n < 8 or np.ptp(v) == 0:
        return np.nan, np.nan, np.nan
    D = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
    with np.errstate(divide="ignore"):
        W = np.where(D > 0, 1 / D, 0.0)
    W = W / W.sum(axis=1, keepdims=True)

    def I(z):
        z = z - z.mean(); return float((W * np.outer(z, z)).sum() / (z ** 2).sum())

    obs = I(v)
    perm = np.array([I(rng.permutation(v)) for _ in range(n_perm)])
    return obs, float(-1 / (n - 1)), float((1 + (np.abs(perm) >= abs(obs)).sum()) / (n_perm + 1))


def group_summary(df, gcol, score) -> pd.DataFrame:
    if gcol not in df.columns or score not in df.columns:
        return pd.DataFrame()
    d = df[[gcol, score]].dropna()
    rows = []
    for g, b in d.groupby(gcol, sort=False):
        x = b[score].astype(float)
        rows.append({"Index": score, "Grouping": gcol, "Group": g, "N": len(x), "Mean": x.mean(),
                     "SD": x.std(ddof=1) if len(x) > 1 else np.nan, "Median": x.median(),
                     "Q1": x.quantile(.25), "Q3": x.quantile(.75), "Min": x.min(), "Max": x.max()})
    out = pd.DataFrame(rows)
    if gcol == URBAN_COL:
        order = {c: i for i, c in enumerate(ordered_cats(d[gcol]))}
        out = out.sort_values("Group", key=lambda s: s.map(order))
    return out


# =============================================================================
# 9. FIGURES
# =============================================================================
class Fig:
    def __init__(self, out: Path, formats: Sequence[str], dpi: int):
        self.out, self.formats, self.dpi = out, formats, dpi

    def save(self, fig, stem: str) -> None:
        for f in self.formats:
            fig.savefig(self.out / f"{stem}.{f}", dpi=self.dpi)
        plt.close(fig)


def draw_bands(ax, y: float, breaks: Sequence[float], h: float = 0.5) -> None:
    edges = [0, *breaks, 100]
    for lo, hi, c in zip(edges[:-1], edges[1:], CLASS_COLORS):
        ax.add_patch(Rectangle((lo, y - h / 2), hi - lo, h, facecolor=c, edgecolor="white", lw=1.2, zorder=1))


def style_gauge_axis(ax, ymin, ymax) -> None:
    ax.set_xlim(-1, 101); ax.set_ylim(ymin, ymax)
    ax.set_xticks(range(0, 101, 10))
    for s in ["left", "right", "top"]:
        ax.spines[s].set_visible(False)
    ax.set_yticks([]); ax.set_xlabel("NASI stress score (0 = reference-like, 100 = maximal hypothesised stress)")


def class_legend(ax, breaks, ncol=5, y=-0.28) -> None:
    edges = [0, *breaks, 100]
    h = [Patch(facecolor=c, label=f"{l} ({a:g}–{b:g})") for c, l, a, b in zip(CLASS_COLORS, CLASS_LABELS, edges[:-1], edges[1:])]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol, frameon=False, fontsize=8)


def plot_gauge_groups(df, score, breaks, fg: Fig, stem: str) -> None:
    if score not in df.columns or URBAN_COL not in df.columns:
        return
    cats = ordered_cats(df[URBAN_COL])
    rowsl = [("All samples", df[score].dropna().to_numpy())] + \
            [(c, df.loc[df[URBAN_COL].astype(str) == c, score].dropna().to_numpy()) for c in cats]
    fig, ax = plt.subplots(figsize=(10, 0.95 * len(rowsl) + 2.2))
    for i, (lab, v) in enumerate(rowsl[::-1]):
        draw_bands(ax, i, breaks, 0.5)
        if len(v):
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([q1, q3], [i, i], color="black", lw=6, solid_capstyle="butt", zorder=3, alpha=.85)
            ax.scatter(v, np.full(len(v), i), s=20, facecolor="white", edgecolor="black", lw=.7, zorder=4)
            ax.scatter([med], [i + 0.42], marker="v", s=110, color="black", zorder=5)
            ax.text(101.5, i, f"median {med:.1f}\n[IQR {q1:.1f}–{q3:.1f}]", va="center", fontsize=8)
        ax.text(-2.5, i, f"{lab}\n(n={len(v)})", ha="right", va="center", fontsize=9)
    style_gauge_axis(ax, -0.6, len(rowsl) - 0.2)
    ax.set_title(f"{score}: linear gauge by urbanization (▼ median, bar = IQR, dots = samples)")
    class_legend(ax, breaks, y=-0.17)
    fig.subplots_adjust(left=0.14, right=0.84)
    fg.save(fig, stem)


def plot_gauge_samples(df, score, labels: pd.Series, breaks, fg: Fig, stem: str, per_page: int = 30) -> None:
    if score not in df.columns:
        return
    lo_c, hi_c = f"{score}_Boot_CI_low", f"{score}_Boot_CI_high"
    d = df.assign(_lab=labels.values).dropna(subset=[score]).sort_values(score, ascending=False)
    for pg, start in enumerate(range(0, len(d), per_page), 1):
        blk = d.iloc[start:start + per_page]
        fig, ax = plt.subplots(figsize=(10, 0.42 * len(blk) + 2.0))
        for i, (_, r) in enumerate(blk.iloc[::-1].iterrows()):
            draw_bands(ax, i, breaks, 0.55)
            v = r[score]
            if lo_c in d.columns and np.isfinite(r.get(lo_c, np.nan)):
                ax.plot([r[lo_c], r[hi_c]], [i, i], color="black", lw=2.2, zorder=3)
                ax.plot([r[lo_c]] * 2, [i - .15, i + .15], color="black", lw=1.2, zorder=3)
                ax.plot([r[hi_c]] * 2, [i - .15, i + .15], color="black", lw=1.2, zorder=3)
            ax.scatter([v], [i], marker="D", s=34, color="white", edgecolor="black", zorder=5)
            ax.scatter([v], [i + 0.45], marker="v", s=40, color="black", zorder=5)
            cl = classify([v], breaks)[0]
            ax.text(101.5, i, f"{v:.1f}  {cl}", va="center", fontsize=7.5)
            ax.text(-2, i, str(r["_lab"]), ha="right", va="center", fontsize=7.5)
        style_gauge_axis(ax, -0.7, len(blk) - 0.2)
        ax.set_title(f"{score}: all samples ranked (◆ score; black line = 95% reference-bootstrap interval) — page {pg}")
        class_legend(ax, breaks, y=-0.10 - 6 / max(len(blk), 6) * 0.1)
        fig.subplots_adjust(left=0.2, right=0.84)
        fg.save(fig, f"{stem}_page{pg}")


def plot_individual_gauge(row: pd.Series, label: str, score: str, dom_cols: Dict[str, str], breaks,
                          out_dir: Path, dpi: int) -> None:
    items = [("NASI", row.get(score), row.get(f"{score}_Boot_CI_low"), row.get(f"{score}_Boot_CI_high"))]
    items += [(k, row.get(c), np.nan, np.nan) for k, c in dom_cols.items()]
    fig, ax = plt.subplots(figsize=(9, 0.8 * len(items) + 2.2))
    for i, (lab, v, lo, hi) in enumerate(items[::-1]):
        main = lab == "NASI"
        draw_bands(ax, i, breaks, 0.62 if main else 0.36)
        if pd.notna(v):
            if pd.notna(lo) and pd.notna(hi):
                ax.plot([lo, hi], [i, i], color="black", lw=3, zorder=3)
            ax.scatter([v], [i + (0.5 if main else 0.3)], marker="v", s=150 if main else 70, color="black", zorder=5)
            ax.text(101.5, i, f"{v:.1f}", va="center", fontsize=11 if main else 9, fontweight="bold" if main else None)
        ax.text(-2, i, lab.replace("Domain_", ""), ha="right", va="center", fontsize=10 if main else 8.5)
    style_gauge_axis(ax, -0.7, len(items) - 0.1)
    v0 = items[0][1]
    ax.set_title(f"{label} — {score} = {v0:.1f} ({classify([v0], breaks)[0]})" if pd.notna(v0) else f"{label} — {score}: NA")
    class_legend(ax, breaks, y=-0.22)
    fig.subplots_adjust(left=0.16, right=0.88)
    safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(label))
    fig.savefig(out_dir / f"Gauge_{score}_{safe}.png", dpi=dpi)
    plt.close(fig)


def plot_boxes(df, score_cols, fg: Fig) -> None:
    if URBAN_COL not in df.columns:
        return
    cols = [c for c in score_cols if c in df.columns and df[c].notna().any()]
    if not cols:
        return
    cats = ordered_cats(df[URBAN_COL]); colr = group_style(cats)
    tr = sorted(df[TRANSECT_COL].dropna().astype(str).unique()) if TRANSECT_COL in df.columns else []
    fig, axes = plt.subplots(1, len(cols), figsize=(5.8 * len(cols), 4.8), squeeze=False)
    rng = np.random.default_rng(1)
    for ax, sc in zip(axes[0], cols):
        arr = [df.loc[df[URBAN_COL].astype(str) == c, sc].dropna().to_numpy() for c in cats]
        ax.boxplot(arr, showmeans=True, showfliers=False, widths=.55)
        for j, (c, a) in enumerate(zip(cats, arr), 1):
            sub = df[df[URBAN_COL].astype(str) == c].dropna(subset=[sc])
            for _, r in sub.iterrows():
                mk = MARKERS[tr.index(str(r[TRANSECT_COL])) % len(MARKERS)] if tr else "o"
                ax.scatter(j + rng.normal(0, .06), r[sc], s=26, marker=mk, color=colr[c], alpha=.85, edgecolor="k", lw=.4, zorder=3)
        ax.set_xticks(range(1, len(cats) + 1)); ax.set_xticklabels(cats, rotation=15)
        ax.set_ylabel("NASI score (0–100)"); ax.set_title(sc)
    if tr:
        axes[0][-1].legend(handles=[plt.Line2D([], [], marker=MARKERS[i % len(MARKERS)], ls="", color="gray", label=t) for i, t in enumerate(tr)],
                           title=TRANSECT_COL, loc="best", fontsize=8)
    fig.suptitle("NASI across urbanization categories", y=1.02); fig.tight_layout()
    fg.save(fig, "01_NASI_by_urbanization")


def plot_corr(df, cols, fg: Fig) -> None:
    cols = [c for c in dict.fromkeys(cols) if c in df.columns]
    if len(cols) < 2:
        return
    corr = df[cols].apply(pd.to_numeric, errors="coerce").corr(method="spearman")
    fig, ax = plt.subplots(figsize=(max(6, .6 * len(cols)), max(5, .55 * len(cols))))
    im = ax.imshow(corr.to_numpy(), vmin=-1, vmax=1, cmap="coolwarm")
    ax.set_xticks(range(len(cols))); ax.set_yticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=55, ha="right"); ax.set_yticklabels(cols)
    for i in range(len(cols)):
        for j in range(len(cols)):
            if np.isfinite(corr.iloc[i, j]):
                ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center", fontsize=7)
    ax.set_title("Spearman correlations among candidate indicators"); fig.colorbar(im, ax=ax, label="rho")
    fig.tight_layout(); fg.save(fig, "02_Candidate_indicator_correlations")


def plot_domain_by_group(df, dom_cols: List[str], fg: Fig) -> None:
    dom_cols = [c for c in dom_cols if c in df.columns]
    if not dom_cols or URBAN_COL not in df.columns:
        return
    cats = ordered_cats(df[URBAN_COL]); colr = group_style(cats)
    fig, ax = plt.subplots(figsize=(max(7, 2.3 * len(dom_cols)), 4.6))
    w = 0.8 / len(cats)
    for k, c in enumerate(cats):
        data = [df.loc[df[URBAN_COL].astype(str) == c, d].dropna().to_numpy() for d in dom_cols]
        pos = np.arange(len(dom_cols)) + (k - (len(cats) - 1) / 2) * w
        bp = ax.boxplot(data, positions=pos, widths=w * .85, patch_artist=True, showfliers=False)
        for b in bp["boxes"]:
            b.set_facecolor(colr[c]); b.set_alpha(.75)
        for m in bp["medians"]:
            m.set_color("black")
    ax.set_xticks(range(len(dom_cols))); ax.set_xticklabels([c.replace("_Domain_", ": ") for c in dom_cols])
    ax.set_ylabel("Domain score (0–100)")
    ax.legend(handles=[Patch(facecolor=colr[c], label=c) for c in cats], fontsize=8, ncol=len(cats), loc="upper center", bbox_to_anchor=(.5, 1.12))
    fig.tight_layout(); fg.save(fig, "03_Domain_scores_by_urbanization")


def plot_sensitivity(scores: pd.DataFrame, mat: pd.DataFrame, fg: Fig) -> None:
    if scores.shape[1] < 2:
        return
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 6.2), gridspec_kw={"width_ratios": [1.1, 1]})
    a1.boxplot([scores[c].dropna() for c in scores.columns], showmeans=True, vert=False)
    a1.set_yticks(range(1, scores.shape[1] + 1)); a1.set_yticklabels(scores.columns, fontsize=7); a1.invert_yaxis()
    a1.set_xlabel("Score (0–100)"); a1.set_title("Score distribution per scenario")
    m = mat.set_index("Scenario"); im = a2.imshow(m.to_numpy(), vmin=0, vmax=1, cmap="viridis")
    a2.set_xticks(range(len(m))); a2.set_yticks(range(len(m)))
    a2.set_xticklabels(m.columns, rotation=75, ha="right", fontsize=6); a2.set_yticklabels(m.index, fontsize=6)
    a2.set_title("Spearman rank agreement between scenarios"); fig.colorbar(im, ax=a2, fraction=.04)
    fig.tight_layout(); fg.save(fig, "04_Sensitivity_scenarios")


def plot_scatter_env(df, score, env_tbl: pd.DataFrame, fg: Fig) -> None:
    envs = [e for e in ["Imperv", "NDVI"] if e in df.columns]
    if not envs or score not in df.columns:
        return
    cats = ordered_cats(df[URBAN_COL]) if URBAN_COL in df.columns else []; colr = group_style(cats)
    fig, axes = plt.subplots(1, len(envs), figsize=(5.4 * len(envs), 4.5), squeeze=False)
    for ax, e in zip(axes[0], envs):
        d = df[[score, e] + ([URBAN_COL] if cats else [])].dropna()
        for c in (cats or [None]):
            s = d[d[URBAN_COL].astype(str) == c] if c else d
            ax.scatter(s[e], s[score], s=32, color=colr.get(c, "gray"), edgecolor="k", lw=.4, label=c)
        if len(d) > 3:
            k, b = np.polyfit(d[e], d[score], 1); xs = np.linspace(d[e].min(), d[e].max(), 50)
            ax.plot(xs, k * xs + b, color="black", lw=1.2, ls="--")
        t = env_tbl[(env_tbl["Index"] == score) & (env_tbl["Environmental_variable"] == e)] if not env_tbl.empty else pd.DataFrame()
        if len(t):
            r = t.iloc[0]
            ax.text(.03, .97, f"rho = {r.Spearman_rho:.2f} [{r.Rho_CI_low:.2f}, {r.Rho_CI_high:.2f}]\nwithin-transect perm. p = {r.Within_Transect_perm_p:.3g}",
                    transform=ax.transAxes, va="top", fontsize=8, bbox=dict(boxstyle="round", fc="white", ec="gray", alpha=.85))
        ax.set_xlabel(e); ax.set_ylabel(score)
    if cats:
        axes[0][0].legend(fontsize=7, loc="lower right")
    fig.suptitle("Post-construction consistency checks (not independent validation)", y=1.02)
    fig.tight_layout(); fg.save(fig, f"07_{score}_vs_environment")


def roc_points(neg, pos) -> Tuple[np.ndarray, np.ndarray]:
    neg = neg[np.isfinite(neg)]; pos = pos[np.isfinite(pos)]
    th = np.unique(np.concatenate([neg, pos, [-np.inf, np.inf]]))[::-1]
    return np.array([(neg >= t).mean() for t in th]), np.array([(pos >= t).mean() for t in th])


def plot_roc(df, score_cols, cons, fg: Fig) -> None:
    if not cons:
        return
    fig, axes = plt.subplots(1, len(cons), figsize=(5.2 * len(cons), 4.8), squeeze=False)
    for ax, (cname, neg, pos) in zip(axes[0], cons):
        for sc, col in zip(score_cols, ["#c0392b", "#2a6fba", "#2e9e5b", "#8e44ad", "#e67e22", "#7f8c8d"]):
            if sc not in df.columns:
                continue
            f, t = roc_points(df.loc[neg, sc].to_numpy(float), df.loc[pos, sc].to_numpy(float))
            ax.plot(f, t, color=col, lw=1.8, label=f"{sc} (AUC {auc_score(df.loc[neg, sc], df.loc[pos, sc]):.2f})")
        ax.plot([0, 1], [0, 1], color="gray", ls=":")
        ax.set_xlabel("False-positive rate"); ax.set_ylabel("True-positive rate"); ax.set_title(f"ROC: {cname}"); ax.legend(fontsize=7)
    fig.tight_layout(); fg.save(fig, "08_ROC_curves")


def plot_caterpillar(df, score, breaks, labels, fg: Fig) -> None:
    if score not in df.columns:
        return
    d = df.assign(_lab=labels.values).dropna(subset=[score]).sort_values(score).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(max(8, .3 * len(d) + 3), 4.8))
    edges = [0, *breaks, 100]
    for lo, hi, c in zip(edges[:-1], edges[1:], CLASS_COLORS):
        ax.axhspan(lo, hi, color=c, alpha=.15, lw=0)
    lo_c, hi_c = f"{score}_Boot_CI_low", f"{score}_Boot_CI_high"
    if lo_c in d.columns:
        ax.errorbar(d.index, d[score], yerr=[(d[score] - d[lo_c]).clip(lower=0), (d[hi_c] - d[score]).clip(lower=0)],
                    fmt="none", ecolor="gray", lw=1.2, capsize=2)
    colr = group_style(ordered_cats(df[URBAN_COL])) if URBAN_COL in df.columns else {}
    ax.scatter(d.index, d[score], s=40, c=[colr.get(str(g), "k") for g in d.get(URBAN_COL, ["x"] * len(d))], edgecolor="k", zorder=3)
    ax.set_xticks(d.index); ax.set_xticklabels(d["_lab"], rotation=90, fontsize=7); ax.set_ylim(0, 100)
    ax.set_ylabel("NASI score"); ax.set_title(f"{score}: ranked samples with 95% bootstrap interval and class bands")
    if colr:
        ax.legend(handles=[Patch(facecolor=v, label=k) for k, v in colr.items()], fontsize=7, loc="upper left")
    fig.tight_layout(); fg.save(fig, f"09_{score}_ranked_caterpillar")


def plot_class_composition(df, score, fg: Fig) -> None:
    cc = f"{score}_Class"
    if cc not in df.columns or URBAN_COL not in df.columns:
        return
    cats = ordered_cats(df[URBAN_COL])
    ct = pd.crosstab(df[URBAN_COL].astype(str), df[cc]).reindex(index=cats, columns=CLASS_LABELS, fill_value=0)
    pct = ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, ax = plt.subplots(figsize=(7.5, 4.3)); bottom = np.zeros(len(cats))
    for lab, c in zip(CLASS_LABELS, CLASS_COLORS):
        ax.bar(cats, pct[lab].fillna(0), bottom=bottom, color=c, label=lab, edgecolor="white"); bottom += pct[lab].fillna(0).to_numpy()
    ax.set_ylabel("% of samples"); ax.set_title(f"{score}: stress-class composition"); ax.legend(fontsize=7, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout(); fg.save(fig, f"10_{score}_class_composition")


def plot_domain_plane(df, fg: Fig) -> None:
    a, b = "Core_Domain_Maturity", "Core_Domain_Structure"
    if a not in df.columns or b not in df.columns:
        return
    cats = ordered_cats(df[URBAN_COL]) if URBAN_COL in df.columns else []; colr = group_style(cats)
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    for c in (cats or [None]):
        s = df[df[URBAN_COL].astype(str) == c] if c else df
        ax.scatter(s[a], s[b], s=40, color=colr.get(c, "gray"), edgecolor="k", lw=.5, label=c)
    ax.plot([0, 100], [0, 100], color="gray", ls=":"); ax.set_xlim(-2, 102); ax.set_ylim(-2, 102)
    ax.set_xlabel("Maturity-domain stress score"); ax.set_ylabel("Structure-domain stress score")
    ax.set_title("Domain plane (off-diagonal = domains disagree)")
    if cats:
        ax.legend(fontsize=8)
    fig.tight_layout(); fg.save(fig, "11_Domain_plane")


def plot_auc_comparison(auc_raw: pd.DataFrame, auc_scores: pd.DataFrame, fg: Fig) -> None:
    if auc_raw.empty or auc_scores.empty:
        return
    cname = auc_scores["Contrast"].iloc[0]
    r = auc_raw[auc_raw["Contrast"] == cname].sort_values("AUC_best_direction_posthoc", ascending=False).head(14)
    s = auc_scores[auc_scores["Contrast"] == cname]
    labs = list(s["Score"]) + list(r["Indicator"]); vals = list(s["AUC"]) + list(r["AUC_best_direction_posthoc"])
    cols = ["#c0392b"] * len(s) + ["#7f8c8d"] * len(r)
    fig, ax = plt.subplots(figsize=(7.5, .32 * len(labs) + 1.5))
    ax.barh(labs[::-1], vals[::-1], color=cols[::-1]); ax.axvline(.5, color="k", ls=":")
    ax.set_xlim(0, 1); ax.set_xlabel("AUC"); ax.set_title(f"Discrimination: {cname}\n(red = NASI, grey = single indicators, best direction chosen post hoc → optimistic)")
    fig.tight_layout(); fg.save(fig, "12_AUC_NASI_vs_single_indicators")


# =============================================================================
# 10. CALIBRATION, REPORT
# =============================================================================
def calibration_payload(input_path, sha, method, ref_def, n_ref, breaks, idx_blocks, config) -> Dict[str, Any]:
    return {"schema_version": SCHEMA, "version": VERSION, "created_utc": datetime.now(timezone.utc).isoformat(),
            "input_file": str(input_path), "input_sha256": sha, "method": method,
            "reference": {"definition": ref_def, "n": int(n_ref)}, "class_breaks": list(breaks),
            "class_labels": CLASS_LABELS, "index_calibrations": idx_blocks, "configuration": config,
            "warning": "Scores are relative to this saved reference. Apply the same JSON to new data for comparability."}


def spec_from_frozen(block: Dict[str, Any]) -> Spec:
    return [(rec["domain"], col, int(rec["direction"])) for col, rec in block["components"].items()]


def write_report(path: Path, ctx: Dict[str, Any], T: Dict[str, pd.DataFrame], flags: List[str]) -> None:
    def tab(name, cols=None, n=60):
        d = T.get(name)
        if d is None or d.empty:
            return "  (not available)"
        d = d[cols] if cols else d
        return d.head(n).to_string(index=False, float_format=lambda x: f"{x:.3f}")
    L = ["=" * 90, "NASI v3 — AUDIT & RESULTS REPORT", "=" * 90,
         f"Generated UTC : {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
         f"Python/Platform: {sys.version.split()[0]} | {platform.platform()}",
         f"Input         : {ctx['input']}  (sha256 {ctx['sha'][:16]}...)",
         f"Rows          : {ctx['n']}", f"Scoring method: {ctx['method']}",
         f"Reference     : {ctx['ref_def']}  (n={ctx['n_ref']})",
         f"Class breaks  : {ctx['breaks']}", f"Calibration   : {'FROZEN JSON' if ctx['frozen'] else 'fitted on this dataset (reference rows leave-one-out)'}", "",
         "AUTOMATIC FLAGS", "-" * 90]
    L += [f"  [!] {f}" for f in flags] or ["  none"]
    L += ["", "1. DESIGN", "-" * 90,
          f"NASI_Core     : {ctx['core_spec']}", f"NASI_Extended : {ctx['ext_spec'] or 'not calculated'}",
          "Environmental variables, Urbanization (except for defining reference sites) and NSH were NOT used for directions/weights.",
          "Higher score = higher hypothesised anthropogenic stress. Each domain has equal weight unless stated.", "",
          "2. FORMULA / DATA AUDIT", "-" * 90, tab("Formula_audit"), "", tab("Range_audit"), "", tab("Outlier_audit", n=20), "",
          "3. SATURATION (share of scores at floor/ceiling)", "-" * 90, tab("Saturation"), "",
          "4. GROUP DIFFERENCES / TREND", "-" * 90, tab("Group_tests"), "", tab("Pairwise_tests"), "",
          "5. DISCRIMINATION (AUC)", "-" * 90, tab("AUC_contrasts"), "",
          "6. ENVIRONMENTAL CONSISTENCY (same-sample, not validation)", "-" * 90,
          tab("Env_associations", ["Index", "Environmental_variable", "N_pairwise", "Spearman_rho", "Rho_CI_low", "Rho_CI_high",
                                   "Partial_rho_given_Transect", "Within_Transect_perm_p", "Consistent_with_expectation"]), "",
          "7. DIRECTION AUDIT", "-" * 90, tab("Direction_audit"), "",
          "8. DOMAIN CONTRIBUTION / REDUNDANCY", "-" * 90, tab("Domain_contribution"), "",
          "9. UNCERTAINTY", "-" * 90, tab("Bootstrap_summary"), "", tab("LOTO_summary"), "",
          "10. SENSITIVITY", "-" * 90, tab("Sensitivity_summary"), "",
          "11. SPATIAL AUTOCORRELATION", "-" * 90, tab("Spatial_autocorr"), "",
          "12. LIMITATIONS", "-" * 90,
          "1) Scores are relative to the reference set, not universal ecological-health thresholds; class breaks are provisional.",
          "2) With few reference rows, reference parameters are uncertain; see bootstrap intervals and class confidence.",
          "3) FDiv/RaoQ/extra-domain directions are hypotheses; check Direction_audit and sensitivity before reporting Extended.",
          "4) Same-sample associations with Imperv/NDVI are consistency checks; independent sites/cities are required for validation.",
          "5) Two transects => within-transect permutation tests; random-effects models are not reliable with 2 levels.",
          "6) Raw genus/family abundances are needed to recompute MI, SI, BI, EI, CI independently.",
          "7) The index cannot establish causation (moisture, temperature, vegetation, substrate co-vary with urbanization).", "=" * 90]
    path.write_text("\n".join(L), encoding="utf-8")


# =============================================================================
# 11. MAIN
# =============================================================================
def main(argv: Optional[Sequence[str]] = None) -> int:
    global Z_SCALE
    args = parse_args(argv)
    if args.selftest:
        return selftest()
    Z_SCALE = float(args.z_scale)
    if not Z_SCALE > 0:
        raise ValueError("--z-scale must be > 0")
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s", datefmt="%H:%M:%S")
    for noisy in ("fontTools", "matplotlib"):
        logging.getLogger(noisy).setLevel(logging.WARNING)
    rng = np.random.default_rng(args.seed)
    out = Path(args.output).expanduser(); out.mkdir(parents=True, exist_ok=True)
    fig_dir = out / "Figures"; fig_dir.mkdir(exist_ok=True)
    csv_dir = out / "Tables_CSV"; csv_dir.mkdir(exist_ok=True)
    fg = Fig(fig_dir, [f.strip() for f in args.formats.split(",") if f.strip()], args.dpi)
    flags: List[str] = []

    if args.demo:
        df = make_demo(); input_path = Path("DEMO_SYNTHETIC_DATA"); sha = "demo"
        log.info("Using synthetic demonstration data (n=%d).", len(df))
    else:
        input_path = Path(args.input).expanduser(); df = load_input(input_path, args.sheet); sha = sha256_file(input_path)
    df.insert(0, "NASI_Row_ID", np.arange(1, len(df) + 1))
    if args.id_column and args.id_column in df.columns:
        df["NASI_Label"] = df[args.id_column].astype(str)
    else:
        df["NASI_Label"] = [f"S{i:02d}" + (f"|{r}" if r else "") for i, r in
                            zip(df["NASI_Row_ID"], df[URBAN_COL].astype(str).str[:5] if URBAN_COL in df.columns else [""] * len(df))]
    if df["NASI_Label"].duplicated().any():
        flags.append("Duplicate sample labels; row IDs appended."); df["NASI_Label"] += "#" + df["NASI_Row_ID"].astype(str)
    labels = df["NASI_Label"]
    user_bounds = json.loads(args.bounds) if args.bounds else {}

    frozen = json.loads(Path(args.calibration_in).read_text(encoding="utf-8")) if args.calibration_in else None
    if frozen and str(frozen.get("schema_version", "")).split(".")[0] != SCHEMA.split(".")[0]:
        raise ValueError("Calibration file schema is incompatible (need NASI v3 JSON).")

    # ---- resolve specification
    mi_col = resolve_column(df, args.mi_column, ["MI_2_5", "MI2_5", "MI2-5", "MI 2-5"])
    si_col = resolve_column(df, STRUCTURE_COLUMN)
    if frozen is None:
        if mi_col is None or si_col is None:
            raise ValueError(f"Required columns missing (MI: {mi_col}, SI: {si_col}). Columns: {list(df.columns)}")
        core_spec: Spec = [("Maturity", mi_col, -1), ("Structure", si_col, -1)]
        ext_spec: Optional[Spec] = None
        fcol = None if args.functional_indicator == "none" else resolve_column(df, args.functional_indicator)
        extras = []
        for item in args.extra_domain:
            c, _, d = item.partition(":")
            rc = resolve_column(df, c.strip())
            if rc is None or d.strip() not in ("1", "+1", "-1"):
                raise ValueError(f"Bad --extra-domain {item!r}; use COLUMN:+1 or COLUMN:-1 with an existing column.")
            extras.append((f"Extra_{rc}", rc, int(d)))
        if fcol or extras:
            ext_spec = list(core_spec)
            if fcol:
                ext_spec.append(("Functional", fcol, int(args.functional_direction)))
            ext_spec += extras
        core_w = [float(x) for x in args.core_weights.split(",")]
        if len(core_w) != 2 or min(core_w) <= 0:
            raise ValueError("--core-weights needs two positive numbers.")
        method = args.method
        breaks = [float(x) for x in args.class_breaks.split(",")] if args.class_breaks else DEFAULT_BREAKS[method]
    else:
        core_spec = spec_from_frozen(frozen["index_calibrations"]["NASI_Core"])
        ext_blk = frozen["index_calibrations"].get("NASI_Extended")
        ext_spec = spec_from_frozen(ext_blk) if ext_blk else None
        core_w = frozen["index_calibrations"]["NASI_Core"]["weights"]
        method = frozen["method"]; breaks = frozen["class_breaks"]
        mi_col, si_col = core_spec[0][1], core_spec[1][1]
    if len(breaks) != 4 or sorted(breaks) != list(breaks):
        raise ValueError("Class breaks must be four increasing numbers.")
    all_cols = {c for _, c, _ in (core_spec + (ext_spec or []))}
    for c in set(all_cols) | {"MI", "MI 2_5", "BI", "CWM_cp", "RaoQ", "FDiv", "EI", "CI", "NCR", "PPI"}:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    for _, c, _ in core_spec + (ext_spec or []):
        if df[c].notna().sum() < 8:
            raise ValueError(f"{c!r} has fewer than 8 numeric values.")

    # ---- reference
    if frozen:
        ref_mask = np.zeros(len(df), bool); ref_def = frozen["reference"]["definition"]; n_ref = frozen["reference"]["n"]
    else:
        ref_mask, ref_def = make_reference_mask(df, args.reference_column, args.reference_values.split(","), args.min_reference_n, flags)
        n_ref = int(ref_mask.sum())

    # ---- indices
    T: Dict[str, pd.DataFrame] = {}
    idx_info: Dict[str, Dict[str, Any]] = {}
    cal_blocks: Dict[str, Any] = {}
    todo = [("NASI_Core", core_spec, core_w)] + ([("NASI_Extended", ext_spec, None)] if ext_spec else [])
    for name, sp, w in todo:
        blk = frozen["index_calibrations"][name] if frozen else None
        sc, dom, params = build_index(df, sp, method, ref_mask, user_bounds, w, loo=True, frozen=blk)
        pre = "Core" if name == "NASI_Core" else "Extended"
        df[name] = sc
        for c in dom.columns:
            df[f"{pre}_{c}"] = dom[c]
        df[f"{name}_Class"] = classify(sc, breaks)
        idx_info[name] = {"spec": sp, "weights": w, "params": params, "dom_cols": [f"{pre}_{c}" for c in dom.columns]}
        cal_blocks[name] = {"weights": list(w) if w else [1.0] * len(sp), "components": params,
                            "aggregation": "weighted mean of domain scores (one indicator per domain)"}
        if name == "NASI_Extended":
            cal_blocks[name]["status"] = "hypothesis_based_exploratory"
        if sc.notna().sum() < 8:
            raise ValueError(f"{name}: fewer than 8 complete rows.")

    # ---- uncertainty
    boot_tabs, loto_tabs = [], []
    if frozen is None:
        for name, info in idx_info.items():
            ctable, stab = bootstrap_index(df, info["spec"], method, ref_mask, user_bounds, info["weights"], args.bootstrap, rng, breaks)
            if ctable is not None:
                for c in ctable.columns:
                    df[f"{name}_{c}"] = ctable[c]
                boot_tabs.append(stab.assign(Index=name))
                mrho = stab.loc[stab.Metric == "Median_rank_stability_rho", "Value"].iloc[0]
                if np.isfinite(mrho) and mrho < 0.9:
                    flags.append(f"{name}: median bootstrap rank stability {mrho:.2f} < 0.90 (unstable reference).")
            held, ltab = leave_one_group_out(df, info["spec"], method, ref_mask, user_bounds, info["weights"], df[name], breaks)
            if held is not None:
                df[f"{name}_LOTO"] = held; loto_tabs.append(ltab.assign(Index=name))
                pooled = ltab.loc[ltab.Held_out == "ALL_FOLDS_POOLED", "Spearman_with_full"].iloc[0]
                if np.isfinite(pooled) and pooled < 0.8:
                    flags.append(f"{name}: leave-one-transect-out rank agreement {pooled:.2f} < 0.80.")
        if boot_tabs:
            T["Bootstrap_summary"] = pd.concat(boot_tabs, ignore_index=True)
        if loto_tabs:
            T["LOTO_summary"] = pd.concat(loto_tabs, ignore_index=True)
    else:
        log.info("Frozen calibration: bootstrap, LOTO and sensitivity skipped.")

    # ---- sensitivity
    sens_scores = pd.DataFrame(index=df.index)
    if frozen is None:
        ctx_s = {"mi_col": mi_col, "si_col": si_col, "core_spec": core_spec, "ext_spec": ext_spec, "method": method,
                 "ref_mask": ref_mask, "bounds": user_bounds, "core_w": core_w}
        sens_scores, sens_sum, sens_mat = run_sensitivity(df, ctx_s)
        T["Sensitivity_summary"], T["Sensitivity_rank_matrix"] = sens_sum, sens_mat
        if "Spearman_with_baseline" in sens_sum.columns:
            bad = sens_sum[(sens_sum["Spearman_with_baseline"] < 0.8) & ~sens_sum["Scenario"].str.contains("diagnostic|_neg|drop_")]
            for s in bad["Scenario"]:
                flags.append(f"Sensitivity: scenario {s} has rank agreement <0.80 with its baseline.")

    # ---- audits
    T.update(build_input_audit(df, all_cols))
    fa = T["Formula_audit"]
    if not fa.empty and (fa["Flag"] == "CRITICAL_REVIEW").any():
        flags.append("SI + BI equals 100 exactly: verify SI/BI formulas from raw guild abundances before interpretation.")
    if "Range_audit" in T and not T["Range_audit"].empty and (T["Range_audit"]["Flag"] == "OUT_OF_RANGE").any():
        flags.append("Some indicators lie outside their theoretical range (see Range_audit).")
    full_spec = core_spec + [s for s in (ext_spec or []) if s not in core_spec]
    T["Direction_audit"] = direction_audit(df, full_spec)
    da = T["Direction_audit"]
    for _, r in da[(da["Reference"].isin(["Imperv", "Urbanization"])) & (da["Consistent"] == False)].iterrows():  # noqa: E712
        flags.append(f"Direction audit: {r['Component']} ({r['Direction']:+d}) is NOT consistent with expected stress direction vs {r['Reference']} (rho={r['Spearman_rho_oriented']:.2f}).")

    # saturation + domain contribution
    sat = []
    for name, info in idx_info.items():
        for c in [name] + info["dom_cols"]:
            s = df[c].dropna()
            sat.append({"Score": c, "N": len(s), "Pct_at_0": float((s <= 1e-9).mean() * 100), "Pct_at_100": float((s >= 100 - 1e-9).mean() * 100),
                        "Pct_<=5": float((s <= 5).mean() * 100), "Pct_>=95": float((s >= 95).mean() * 100)})
            if (s >= 100 - 1e-9).mean() > .25 or (s <= 1e-9).mean() > .25:
                flags.append(f"{c}: >25% of scores at floor/ceiling" + (
                    " (saturation: many samples lie far beyond the reference range; read them as 'beyond reference', not as finer gradations)."
                    if method != "percentile" else " (percentile saturation; consider --method reference_z)."))
    T["Saturation"] = pd.DataFrame(sat)
    dc, dcorr = [], []
    for name, info in idx_info.items():
        cols = info["dom_cols"]
        for c in cols:
            r, p, n = safe_spearman(df[c], df[name])
            dc.append({"Index": name, "Domain_score": c, "Spearman_with_index": r, "N": n, "Variance_of_score": float(df[c].var())})
        if len(cols) > 1:
            cm = df[cols].corr(method="spearman")
            for a, b in combinations(cols, 2):
                dcorr.append({"Index": name, "Domain_A": a, "Domain_B": b, "Spearman_rho": cm.loc[a, b],
                              "Flag": "REDUNDANT_DOMAINS" if abs(cm.loc[a, b]) >= .85 else ("OPPOSED_DOMAINS" if cm.loc[a, b] < 0 else "ok")})
                if abs(cm.loc[a, b]) >= .85:
                    flags.append(f"{name}: domains {a} and {b} are highly correlated (|rho|>=0.85); they may not be independent.")
    T["Domain_contribution"] = pd.DataFrame(dc); T["Domain_correlation"] = pd.DataFrame(dcorr)

    # ---- validation statistics
    index_cols = list(idx_info)
    n_perm = max(199, int(args.permutations))
    gt, pw = [], []
    for ic in index_cols + [c for i in idx_info.values() for c in i["dom_cols"]]:
        for g in [URBAN_COL, TRANSECT_COL]:
            a, b = group_tests(df, ic, g, n_perm, args.bootstrap, rng)
            gt.append(a); pw.append(b)
    T["Group_tests"] = pd.concat([x for x in gt if not x.empty], ignore_index=True) if any(not x.empty for x in gt) else pd.DataFrame()
    T["Pairwise_tests"] = pd.concat([x for x in pw if not x.empty], ignore_index=True) if any(not x.empty for x in pw) else pd.DataFrame()
    cons = contrasts(df, args)
    dom_all = [c for i in idx_info.values() for c in i["dom_cols"]]
    raw_dirs = {c: d for _, c, d in full_spec}
    T["AUC_contrasts"], T["AUC_vs_indicators"] = auc_tables(df, index_cols + list(dict.fromkeys(dom_all)), raw_dirs, cons, min(args.bootstrap, 1000), rng)
    if not T["AUC_contrasts"].empty:
        for _, r in T["AUC_contrasts"][T["AUC_contrasts"].Score.isin(index_cols)].iterrows():
            if r["AUC"] < .5 or not r["CI_excludes_0.5"]:
                flags.append(f"{r['Score']} AUC {r['AUC']:.2f} for {r['Contrast']}: CI includes 0.5 or AUC<0.5 (weak/no discrimination).")
    T["Env_associations"] = environmental_checks(df, index_cols, n_perm, args.bootstrap, rng)
    gs = [group_summary(df, g, ic) for ic in index_cols for g in [URBAN_COL, TRANSECT_COL]]
    T["Group_summary"] = pd.concat([x for x in gs if not x.empty], ignore_index=True) if any(not x.empty for x in gs) else pd.DataFrame()
    if args.x_column and args.y_column and args.x_column in df.columns and args.y_column in df.columns:
        xy = df[[args.x_column, args.y_column]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        rows = []
        for ic in index_cols:
            obs, ex, p = morans_i(df[ic], xy, n_perm, rng); rows.append({"Variable": ic, "Moran_I": obs, "Expected_I": ex, "Perm_p": p})
            if URBAN_COL in df.columns:  # residual after removing group means
                res = df[ic] - df.groupby(URBAN_COL)[ic].transform("mean")
                obs, ex, p = morans_i(res, xy, n_perm, rng); rows.append({"Variable": f"{ic}_residual_after_{URBAN_COL}", "Moran_I": obs, "Expected_I": ex, "Perm_p": p})
        T["Spatial_autocorr"] = pd.DataFrame(rows)
        for r in rows:
            if np.isfinite(r["Perm_p"]) and r["Perm_p"] < .05:
                flags.append(f"Spatial autocorrelation detected for {r['Variable']} (Moran I={r['Moran_I']:.2f}); samples are not spatially independent.")

    # ---- calibration & metadata
    cfg = {k: v for k, v in vars(args).items() if k not in ("selftest",)}
    payload = calibration_payload(input_path, sha, method, ref_def, n_ref, breaks, cal_blocks, cfg) if frozen is None else {**frozen, "last_applied_utc": datetime.now(timezone.utc).isoformat(), "applied_to": str(input_path)}
    (out / "NASI_v3_calibration.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    flat = [{"Index": n, "Component": c, "Domain": r["domain"], "Direction": r["direction"], **{k: (v if not isinstance(v, list) else f"{len(v)} reference values") for k, v in r["params"].items()}}
            for n, i in idx_info.items() for c, r in i["params"].items()]
    T["Calibration_parameters"] = pd.DataFrame(flat)

    # ---- tables to Excel/CSV
    id_cols = ["NASI_Row_ID", "NASI_Label"] + [c for c in [URBAN_COL, TRANSECT_COL] if c in df.columns]
    score_cols = [c for c in df.columns if c.startswith(("NASI_Core", "NASI_Extended", "Core_Domain", "Extended_Domain"))]
    score_tbl = df[id_cols + [c for _, c, _ in full_spec] + score_cols]
    sens_tbl = pd.concat([df[["NASI_Row_ID", "NASI_Label"]], sens_scores], axis=1) if not sens_scores.empty else pd.DataFrame()
    meta = {"version": VERSION, "schema": SCHEMA, "created_utc": datetime.now(timezone.utc).isoformat(), "input": str(input_path),
            "sha256": sha, "n_rows": int(len(df)), "method": method, "reference": ref_def, "n_reference": int(n_ref),
            "class_breaks": breaks, "core_spec": core_spec, "extended_spec": ext_spec, "seed": args.seed,
            "python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__, "flags": flags}
    readme = pd.DataFrame([
        {"Item": "NASI_Core", "Definition": "Weighted mean of domain stress scores: Maturity (MI, -1) and Structure (SI, -1). Higher = more hypothesised stress."},
        {"Item": "NASI_Extended", "Definition": "Core + functional (FDiv/RaoQ) and any --extra-domain; exploratory, directions are hypotheses."},
        {"Item": "Scoring", "Definition": f"{method}: reference_z = 100*Phi((x-ref median)/robust scale); percentile = reference ECDF; bounded = min-max on theoretical bounds. Reference rows scored leave-one-out."},
        {"Item": "Reference", "Definition": f"{ref_def} (n={n_ref})"},
        {"Item": "Classes", "Definition": f"{dict(zip(CLASS_LABELS, ['<%g' % breaks[0]] + ['%g-%g' % (a, b) for a, b in zip(breaks[:-1], breaks[1:])] + ['>=%g' % breaks[-1]]))}"},
        {"Item": "Bootstrap CI", "Definition": "Reference-bootstrap (stratified by Transect; reference rows out-of-bag). Describes reference uncertainty only."},
        {"Item": "LOTO", "Definition": "Reference refitted without one transect; held-out transect scored; rank agreement with full fit."},
        {"Item": "Environmental checks", "Definition": "Post-construction consistency only; NOT independent validation."},
        {"Item": "Flags", "Definition": " | ".join(flags) if flags else "none"}])
    sheets: Dict[str, pd.DataFrame] = {"Read_me": readme, "All_rows_with_NASI": df, "NASI_scores": score_tbl}
    if not sens_tbl.empty:
        sheets["Sensitivity_scores"] = sens_tbl
    sheets.update({k: v for k, v in T.items() if isinstance(v, pd.DataFrame)})
    xl = out / "NASI_v3_Complete_Analysis.xlsx"
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        for nm, tb in sheets.items():
            if tb is None or tb.empty:
                continue
            tb.to_excel(w, sheet_name=nm[:31], index=False)
            ws = w.sheets[nm[:31]]; ws.freeze_panes = "A2"
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width = min(48, max(10, max(len(str(c.value)) if c.value is not None else 0 for c in col[:60]) + 2))
            write = tb
            write.to_csv(csv_dir / f"{nm}.csv", index=False, encoding="utf-8-sig")
    (out / "NASI_v3_run_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    (out / "NASI_v3_config_used.json").write_text(json.dumps(cfg, indent=2, ensure_ascii=False, default=str), encoding="utf-8")

    # ---- figures
    log.info("Drawing figures ...")
    plot_boxes(df, index_cols, fg)
    plot_corr(df, [mi_col, "MI", "MI 2_5", "CWM_cp", "SI", "BI", "EI", "CI", "PPI", "NCR", "RaoQ", "FRic", "FEve", "FDiv"], fg)
    plot_domain_by_group(df, dom_all, fg)
    if not sens_scores.empty:
        plot_sensitivity(sens_scores, T["Sensitivity_rank_matrix"].fillna(0), fg)
    for ic in index_cols:
        plot_gauge_groups(df, ic, breaks, fg, f"05_{ic}_linear_gauge_by_group")
        plot_gauge_samples(df, ic, labels, breaks, fg, f"06_{ic}_linear_gauge_samples")
        plot_scatter_env(df, ic, T["Env_associations"], fg)
        plot_caterpillar(df, ic, breaks, labels, fg)
        plot_class_composition(df, ic, fg)
    plot_roc(df, index_cols + [c for c in dom_all if c.startswith("Core_")], cons, fg)
    plot_domain_plane(df, fg)
    plot_auc_comparison(T["AUC_vs_indicators"], T["AUC_contrasts"][T["AUC_contrasts"].Score.isin(index_cols[:1])] if not T["AUC_contrasts"].empty else pd.DataFrame(), fg)
    if args.sample_gauges:
        gdir = out / "Gauges"; gdir.mkdir(exist_ok=True)
        for ic, info in idx_info.items():
            dcols = {c.split("Domain_")[-1]: c for c in info["dom_cols"]}
            for i, r in df.iterrows():
                plot_individual_gauge(r, labels[i], ic, dcols, breaks, gdir, 200)

    # ---- report
    ctx = {"input": input_path, "sha": sha, "n": len(df), "method": method, "ref_def": ref_def, "n_ref": n_ref, "breaks": breaks,
           "frozen": bool(frozen), "core_spec": core_spec, "ext_spec": ext_spec}
    rp = out / "NASI_v3_Report.txt"
    write_report(rp, ctx, T, flags)
    print("\n" + "=" * 78 + "\nNASI v3 COMPLETED\n" + "=" * 78)
    print(f"Rows: {len(df)} | method: {method} | reference: {ref_def} (n={n_ref})")
    print(f"Core components    : {[(c, d) for _, c, d in core_spec]}")
    print(f"Extended components: {[(c, d) for _, c, d in ext_spec] if ext_spec else None}")
    print(f"Excel : {xl}\nReport: {rp}\nCalibration: {out / 'NASI_v3_calibration.json'}\nFigures: {fig_dir}")
    if flags:
        print("\nFLAGS:"); [print(f"  [!] {f}") for f in flags]
    return 0


# =============================================================================
# 12. SELF-TEST
# =============================================================================
def selftest() -> int:
    rng = np.random.default_rng(0)
    p = fit_params(np.arange(0, 101, 10.0), "percentile", None)
    s = apply_params([-5, 0, 50, 100, 105], p)
    assert s[0] == 0 and s[-1] == 100 and abs(s[2] - 50) < 1e-9, "percentile clip/midrank"
    ref = rng.normal(0, 1, 500); p = fit_params(ref, "reference_z", None)
    assert abs(apply_params([p["median"]], p)[0] - 50) < 1e-9, "reference_z median=50"
    p = fit_params(None, "bounded", (-5, -2)); assert apply_params([-5, -2, -3.5], p).tolist() == [0.0, 100.0, 50.0]
    assert auc_score([1, 2, 3], [4, 5, 6]) == 1.0 and auc_score([4, 5], [1, 2]) == 0.0 and auc_score([1, 2], [1, 2]) == 0.5
    assert abs(bh_adjust([0.01, 0.04, 0.03])[0] - 0.03) < 1e-9
    arrs = [np.array([1., 2, 3]), np.array([4., 5, 6]), np.array([7., 8, 9])]
    jt, pu, _ = jonckheere(arrs, 999, rng); assert jt == 27 and pu < 0.01, "JT trend"
    assert list(classify([10, 55, 99], DEFAULT_BREAKS["reference_z"])) == ["Reference-like", "Low", "Severe"]
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        main(["--demo", "--output", str(td / "a"), "--bootstrap", "60", "--permutations", "199", "--formats", "png",
              "--x-column", "lon", "--y-column", "lat", "--sample-gauges"])
        for f in ["NASI_v3_Complete_Analysis.xlsx", "NASI_v3_calibration.json", "NASI_v3_Report.txt"]:
            assert (td / "a" / f).exists(), f"missing {f}"
        assert list((td / "a" / "Figures").glob("05_NASI_Core_linear_gauge_by_group.png")), "gauge missing"
        assert list((td / "a" / "Gauges").glob("*.png")), "individual gauges missing"
        a = pd.read_csv(td / "a" / "Tables_CSV" / "All_rows_with_NASI.csv")
        demo = make_demo(); demo.to_csv(td / "new.csv", index=False)
        main(["--input", str(td / "new.csv"), "--output", str(td / "b"), "--calibration-in", str(td / "a" / "NASI_v3_calibration.json"), "--formats", "png"])
        b = pd.read_csv(td / "b" / "Tables_CSV" / "All_rows_with_NASI.csv")
        nonref = a["Urbanization"] != "Natural"
        assert np.allclose(a.loc[nonref, "NASI_Core"], b.loc[nonref, "NASI_Core"], atol=1e-8), "frozen calibration must reproduce non-reference scores"
    print("SELFTEST PASSED")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        raise