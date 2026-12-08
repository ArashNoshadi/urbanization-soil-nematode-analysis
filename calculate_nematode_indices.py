"""
Nematode indices calculator (Python)
- Reads Excel (first sheet by default), expects columns like:
  Transect | Urbanization-Class | Plot_ID | Genus1 | Genus2 | ...
- Expects two control rows (somewhere in sheet) with first-column labels:
  'cp'   -> colonizer-persister value per genus
  'f-h'  -> feeding-habit code per genus  (mapping default provided below)
- Computes many indices per sample row and writes an Excel with indices appended.
- Integrated with body mass database: fuzzy matching for genera, computes abundance-weighted mean mass, mass missing proportion.
- For habitats: computes proportions per category and dominant habitat.
- Outputs additional sheets: Mass_lookup (body mass DB copy), Match_log (genus matching details).
- Vectorized computations for efficiency.

Required packages:
  pip install pandas openpyxl numpy scipy xlsxwriter difflib
"""

import pandas as pd
import numpy as np
from math import log
from scipy.stats import entropy
import difflib
import os
from scipy.spatial.distance import pdist, squareform
import networkx as nx
from scipy.spatial import ConvexHull

# --------------------------- User config (change paths if needed) ---------------------------
input_file = r"G:/Paper/Functional Trait Responses of Soil Nematode Communities/data/Nematode_shahid Afzal_output.xlsx"
sheet_name = 0   # user wrote sheet_name <- 1 (R-style). In pandas use 0 for first sheet.
output_file = r"G:/Paper/Functional Trait Responses of Soil Nematode Communities/data/Nematode_shahid Afzal_indices_output_readwide2.xlsx"

# New: Body mass database path
body_mass_file = r"G:\Paper\Functional Trait Responses of Soil Nematode Communities\body mass\Body Mass per Genus 09-2025.xlsx"
body_mass_sheet = 0  # Assuming first sheet
# ------------------------------------------------------------------------------------------

# ---- helper functions ----
def safe_div(a, b):
    return np.divide(a, b, where=(b!=0), out=np.full_like(a, np.nan))

def pielou_evenness(H, S):
    return np.where(S > 1, H / np.log(S), 0.0)

def normalize_name(s):
    if pd.isna(s):
        return ""
    return str(s).strip().lower().replace('_', ' ').replace('-', ' ')

# ---- read sheet ----
df_raw = pd.read_excel(input_file, sheet_name=sheet_name, dtype=object)

# Normalize column names (strip)
df_raw.columns = [str(c).strip() for c in df_raw.columns]

# Detect the metadata columns (common)
possible_meta = ['Transect', 'Urbanization-Class', 'Plot_ID']
meta_cols = [c for c in possible_meta if c in df_raw.columns]
# For flexibility: if fewer than 3, use what we have; if more, use first 3 found
if len(meta_cols) == 0:
    raise ValueError("No metadata columns found. Please ensure at least one from {possible_meta} exists.")
meta_cols = meta_cols[:3]  # Limit to max 3

# Identify cp and f-h rows (case-insensitive match in first metadata column)
first_meta_col = meta_cols[0]
_mask_cp = df_raw[first_meta_col].astype(str).str.strip().str.lower() == 'cp'
_mask_fh = df_raw[first_meta_col].astype(str).str.strip().str.lower().isin(['f-h', 'f_h', 'fh', 'f-h '])

cp_rows = df_raw[_mask_cp]
fh_rows = df_raw[_mask_fh]

if cp_rows.shape[0] == 0 or fh_rows.shape[0] == 0:
    raise ValueError("Couldn't find rows labelled 'cp' and/or 'f-h' in the first metadata column. "
                     "Please make sure those rows exist and the first column contains exactly 'cp' and 'f-h' strings.")

# if multiple matches, take the last occurrence (commonly they are at the bottom)
cp_row_idx = cp_rows.index.tolist()[-1]
fh_row_idx = fh_rows.index.tolist()[-1]

# Determine genus columns: everything except metadata columns
genus_cols = [c for c in df_raw.columns if c not in meta_cols]

# Extract cp and f-h for each genus (convert to numeric)
cp_series = df_raw.loc[cp_row_idx, genus_cols].astype(float)
fh_series = df_raw.loc[fh_row_idx, genus_cols].astype(float)

# Build mapping of genus -> cp, feeding
genus_cp = cp_series.to_dict()
genus_fh_code = fh_series.to_dict()

# DEFAULT mapping: numeric f-h codes -> feeding groups
# NOTE: **very important**: check your 'f-h' coding scheme. If your codes differ, change this dict.
# For robustness, consider loading this mapping from a separate config file or Excel sheet if the coding varies.
fh_code_map = {
    1: 'bacterivore',   # default assumption often used
    2: 'fungivore',
    3: 'plant_parasite',
    4: 'omnivore',      # could also represent predators/omnivores depending on user's scheme
    5: 'predator'
}
# if your codes are strings, adjust mapping accordingly

# Convert 'data rows' = all rows except cp/f-h rows
data_df = df_raw.drop(index=[cp_row_idx, fh_row_idx]).reset_index(drop=True)

# If genus columns may include other trailing NaNs from cp rows, ensure numeric for data rows
# Use errors='raise' to catch invalid data instead of coercing to NaN/0
for g in genus_cols:
    try:
        data_df[g] = pd.to_numeric(data_df[g], errors='raise').astype(float)
    except ValueError as e:
        raise ValueError(f"Invalid non-numeric data in column '{g}'. Please check and correct the input file. Error: {e}")

# Make a quick mapping genus -> feeding_group (using fh_code_map); if code not in map, mark 'unknown'
genus_feed = {}
for g in genus_cols:
    code = genus_fh_code.get(g, np.nan)
    try:
        code_int = int(code)
    except Exception:
        code_int = None
    genus_feed[g] = fh_code_map.get(code_int, 'unknown')

# Make genus -> cp 
genus_cp_int = {g: genus_cp.get(g, np.nan) for g in genus_cols}  # Keep as float for nan

# ---- New: Load body mass database ----
if not os.path.exists(body_mass_file):
    raise FileNotFoundError(f"Body mass file not found: {body_mass_file}")

bm_df = pd.read_excel(body_mass_file, sheet_name=body_mass_sheet, dtype=object)
# Normalize column names (strip leading/trailing spaces)
bm_df.columns = [str(c).strip() for c in bm_df.columns]
# Normalize genus names
bm_df['Genus'] = bm_df['Genus'].astype(str).str.strip()

# try to detect important columns by name (case-insensitive substring)
col_lc = {c.lower(): c for c in bm_df.columns}
def find_col_containing(keylist):
    # returns first column name containing any of substrings in keylist
    for k in keylist:
        for lc, orig in col_lc.items():
            if k.lower() in lc:
                return orig
    return None

col_genus = find_col_containing(['genus'])
col_mass = find_col_containing(['average mass', 'avg. mass', 'genus average mass', 'average mass μg', 'mass μg', 'average mass'])
col_habitat = find_col_containing(['habitat'])
# fallback checks
if col_genus is None:
    raise ValueError("Can't find 'Genus' column in body mass DB.")
if col_mass is None:
    # try alternative column names
    raise ValueError("Can't find a 'Genus Average Mass' column in body mass DB (look for 'Genus Average Mass μg').")
if col_habitat is None:
    # not critical, but we will proceed and mark habitats as unknown
    print("Warning: 'Habitat' column not found in body mass DB; habitats will be set to 'unknown'.")

# build mapping genus->mass and genus->habitat (normalize names)
# Handle duplicates by averaging mass
bm_df[col_genus] = bm_df[col_genus].astype(str)
mass_map = {}
hab_map = {}
mass_temp = {}  # temp for averaging
count_temp = {}
for _, r in bm_df.iterrows():
    gname_raw = str(r[col_genus])
    gnorm = normalize_name(gname_raw)
    # parse numeric mass (allow comma as decimal)
    mval = r.get(col_mass, None)
    try:
        mnum = float(str(mval).replace(',', '.')) if (mval is not None and str(mval).strip() != '') else np.nan
    except:
        mnum = np.nan
    if not np.isnan(mnum):
        mass_temp[gnorm] = mass_temp.get(gnorm, 0) + mnum
        count_temp[gnorm] = count_temp.get(gnorm, 0) + 1
    hval = r.get(col_habitat, None) if col_habitat is not None else None
    hab_map[gnorm] = normalize_name(hval) if (hval is not None and str(hval).strip()!='') else 'unknown'  # Last habitat wins if duplicate

# Average masses
for gnorm in mass_temp:
    mass_map[gnorm] = mass_temp[gnorm] / count_temp[gnorm]

if any(count_temp.get(gnorm, 0) > 1 for gnorm in count_temp):
    print("Warning: Duplicate genera in body mass DB; averaged masses for duplicates.")

# ---------- match genera from data to mass DB (with fuzzy matching) ----------
bm_keys = list(mass_map.keys())
match_log = []
# create maps to use downstream: data_genus_norm -> matched_bm_genus_norm (or None)
genus_match_map = {}
for g in genus_cols:
    gnorm = normalize_name(g)
    if gnorm in mass_map:
        genus_match_map[g] = gnorm
        match_log.append((g, gnorm, 'exact'))
    else:
        # fuzzy match with difflib
        candidates = difflib.get_close_matches(gnorm, bm_keys, n=1, cutoff=0.8)
        if candidates:
            chosen = candidates[0]
            genus_match_map[g] = chosen
            match_log.append((g, chosen, 'fuzzy'))
        else:
            genus_match_map[g] = None
            match_log.append((g, None, 'no_match'))

print("IMPORTANT: Please MANUALLY REVIEW the 'Match_log' sheet in the output Excel to verify fuzzy matches and avoid potential errors (e.g., mismatched genera like 'Pratylenchus' and 'Pratylenchoides'). Adjust the input data or code if necessary.")

# ---- Vectorized setup ----
abundance_df = data_df[genus_cols]  # DataFrame of samples x genera
genus_list = np.array(genus_cols)
cp_array = np.array([genus_cp_int[g] for g in genus_list])
feed_array = np.array([genus_feed[g] for g in genus_list])

# Total N per sample
total_N_series = abundance_df.sum(axis=1)

# Proportions (for shannon etc.)
p_g_df = abundance_df.div(total_N_series, axis=0).fillna(0)

# Richness S
S_series = (abundance_df > 0).sum(axis=1)

# Shannon H
H_series = entropy(p_g_df, base=np.e, axis=1)

# Evenness J
J_series = pielou_evenness(H_series, S_series)

# Simpson D
D_series = (p_g_df ** 2).sum(axis=1)

# Gini Simpson
Gini_Simpson_series = 1.0 - D_series

# Maturity Index MI
mask_free = (feed_array != 'plant_parasite') & (feed_array != 'unknown') & ~np.isnan(cp_array)
abund_free = abundance_df.loc[:, mask_free]
weighted_free = (abund_free * cp_array[mask_free]).sum(axis=1)
sum_free = abund_free.sum(axis=1)
MI_series = safe_div(weighted_free, sum_free)

# Plant Parasite Index PPI
mask_plant = (feed_array == 'plant_parasite') & ~np.isnan(cp_array)
abund_plant = abundance_df.loc[:, mask_plant]
weighted_plant = (abund_plant * cp_array[mask_plant]).sum(axis=1)
sum_plant = abund_plant.sum(axis=1)
PPI_series = safe_div(weighted_plant, sum_plant)

# Trophic totals
trophic_groups = ['bacterivore', 'fungivore', 'plant_parasite', 'omnivore', 'predator', 'unknown']
troph_counts = {}
for tg in trophic_groups:
    mask = feed_array == tg
    troph_counts[tg] = abundance_df.loc[:, mask].sum(axis=1)

B_series = troph_counts['bacterivore']
F_series = troph_counts['fungivore']
Pp_series = troph_counts['plant_parasite']

# WI
WI_series = safe_div((B_series + F_series), Pp_series)

# NCR
NCR_series = safe_div(B_series, (B_series + F_series))

# cp-specific
mask_ba1 = (feed_array == 'bacterivore') & (cp_array == 1)
Ba1_series = abundance_df.loc[:, mask_ba1].sum(axis=1)

mask_fu2 = (feed_array == 'fungivore') & (cp_array == 2)
Fu2_series = abundance_df.loc[:, mask_fu2].sum(axis=1)

mask_ba2 = (feed_array == 'bacterivore') & (cp_array == 2)
Ba2_series = abundance_df.loc[:, mask_ba2].sum(axis=1)

# Enrich_Fungal_Contribution_Perc (previously misnamed as CI)
denom = (3.2 * Ba1_series + 0.8 * Fu2_series)
Enrich_Fungal_Contribution_Perc_series = 100.0 * safe_div((0.8 * Fu2_series), denom)

# e, b, s
e_comp_series = 3.2 * Ba1_series + 0.8 * Fu2_series
b_comp_series = 0.8 * (Ba2_series + Fu2_series)

structure_weights = {3: 3.2, 4: 3.2, 5: 5.0}  # Corrected weights per Ferris et al. 2001
s_comp_series = pd.Series(0.0, index=abundance_df.index)
for cp_val, w in structure_weights.items():
    mask_s = np.isin(feed_array, ['bacterivore', 'fungivore', 'omnivore', 'predator'])
    mask_s &= (cp_array == cp_val)
    s_comp_series += w * abundance_df.loc[:, mask_s].sum(axis=1)

# EI, SI, BI
EI_series = 100.0 * safe_div(e_comp_series, (e_comp_series + b_comp_series))
SI_series = 100.0 * safe_div(s_comp_series, (s_comp_series + b_comp_series))
BI_series = 100.0 * safe_div(b_comp_series, (b_comp_series + s_comp_series))

# Trophic Diversity TD (Simpson reciprocal)
troph_df = pd.DataFrame(troph_counts)
troph_p = troph_df.div(total_N_series, axis=0).fillna(0)
TD_series = 1.0 / (troph_p ** 2).sum(axis=1)

# SRI (Margalef)
SRI_series = safe_div((S_series - 1), np.log(total_N_series))
SRI_series[total_N_series <= 1] = np.nan

# Trophic Shannon H_trophic
H_trophic_series = entropy(troph_p, base=np.e, axis=1)

# Trophic Evenness J_trophic
num_troph = (troph_df > 0).sum(axis=1)
J_trophic_series = pielou_evenness(H_trophic_series, num_troph)

# FD
FD_series = num_troph

# ---- Mass and Habitat (vectorized where possible) ----
mass_array = np.array([mass_map.get(genus_match_map.get(g), np.nan) for g in genus_list])
hab_array = np.array([hab_map.get(genus_match_map.get(g), 'unknown') for g in genus_list])

# Mass
mask_mass = ~np.isnan(mass_array)
weighted_mass = (abundance_df * mass_array).sum(axis=1)
sum_mass_counts = abundance_df.loc[:, mask_mass].sum(axis=1)
Mass_Weighted_Mean_ug_series = safe_div(weighted_mass, sum_mass_counts)
Mass_Missing_Prop_series = 1 - safe_div(sum_mass_counts, total_N_series)
Mass_Missing_Prop_series[total_N_series == 0] = np.nan

# Habitat proportions (vectorized)
unique_habitats = np.unique(hab_array[~pd.isna(hab_array)])
habitat_props = {}
for h in unique_habitats:
    mask_h = hab_array == h
    sum_h = abundance_df.loc[:, mask_h].sum(axis=1)
    habitat_props[f'Prop_{h.capitalize()}'] = safe_div(sum_h, total_N_series)

# Dominant habitat (vectorized)
habitat_abundance_df = abundance_df.T.groupby(by=hab_array).sum().T
Dominant_Habitat_series = habitat_abundance_df.idxmax(axis=1)
Dominant_Habitat_series[total_N_series == 0] = 'unknown'

# ---- Add MI(2-5) ----
mask_25 = (cp_array >= 2) & (cp_array <= 5) & ~np.isnan(cp_array)
abund_25 = abundance_df.loc[:, mask_25]
weighted_25 = (abund_25 * cp_array[mask_25]).sum(axis=1)
sum_25 = abund_25.sum(axis=1)
MI25_series = safe_div(weighted_25, sum_25)

# ---- Add CWM_cp ----
mask_cp = ~np.isnan(cp_array)
abund_cp = abundance_df.loc[:, mask_cp]
weighted_cp = (abund_cp * cp_array[mask_cp]).sum(axis=1)
sum_cp = abund_cp.sum(axis=1)
CWM_cp_series = safe_div(weighted_cp, sum_cp)

# ---- Dissimilarity matrices ----
# Labels for matrices
if 'Plot_ID' in data_df.columns:
    labels = data_df['Plot_ID']
else:
    labels = abundance_df.index.astype(str)

# Bray-Curtis
bray_matrix = squareform(pdist(abundance_df, metric='braycurtis'))
bray_df = pd.DataFrame(bray_matrix, index=labels, columns=labels)

# Jaccard (on presence/absence)
presence = (abundance_df > 0).astype(int)
jaccard_matrix = squareform(pdist(presence, metric='jaccard'))
jaccard_df = pd.DataFrame(jaccard_matrix, index=labels, columns=labels)

# ---- Indicator Species Analysis ----
if 'Urbanization-Class' in data_df.columns:
    groups = data_df['Urbanization-Class']
    unique_groups = groups.unique()
    n_perm = 999
    indval_results = []
    mean_per_group = abundance_df.groupby(groups).mean()
    sum_of_means = mean_per_group.sum(axis=0)
    for ig, g in enumerate(genus_list):
        obs_iv = []
        for ug in unique_groups:
            mask_g = groups == ug
            abund_g = abundance_df.loc[mask_g, g]
            mean_g = abund_g.mean()
            A = safe_div(mean_g, sum_of_means[g])
            B = (abund_g > 0).mean()
            iv = A * B
            obs_iv.append(iv)
        obs_max_iv = np.max(obs_iv)
        obs_group = unique_groups[np.argmax(obs_iv)]
        
        perm_max_iv = []
        for _ in range(n_perm):
            perm_groups = np.random.permutation(groups)
            perm_mean_per_group = abundance_df.groupby(perm_groups).mean()
            perm_sum_of_means = perm_mean_per_group.sum(axis=0)
            perm_iv = []
            for ug in unique_groups:
                mask_g = perm_groups == ug
                abund_g = abundance_df.loc[mask_g, g]
                mean_g = abund_g.mean()
                A = safe_div(mean_g, perm_sum_of_means[g])
                B = (abund_g > 0).mean()
                iv = A * B
                perm_iv.append(iv)
            perm_max_iv.append(np.max(perm_iv))
        p_val = (np.sum(np.array(perm_max_iv) >= obs_max_iv) + 1) / (n_perm + 1)
        indval_results.append((g, obs_group, obs_max_iv, p_val))
    indval_df = pd.DataFrame(indval_results, columns=['Genus', 'Group', 'IndVal', 'p_value'])
else:
    print("Warning: 'Urbanization-Class' not found; skipping Indicator Species Analysis.")
    indval_df = pd.DataFrame()

# ---- Prepare traits for functional diversity ----
log_mass = np.log(mass_array)  # contains NaNs
traits_df = pd.DataFrame({
    'cp': cp_array,
    'log_mass': log_mass
}, index=genus_list)
traits_df_complete = traits_df.dropna()
genera_complete = traits_df_complete.index.tolist()
genera_missing_traits = [g for g in genus_list if g not in genera_complete]
if genera_missing_traits:
    print("Warning: The following genera have missing traits and are excluded from FD calculations:", ", ".join(genera_missing_traits))

abundance_df_fd = abundance_df[genera_complete]
p_g_df_fd = p_g_df[genera_complete]

# Standardize complete traits
cp_mean = traits_df_complete['cp'].mean()
cp_std = traits_df_complete['cp'].std()
log_mass_mean = traits_df_complete['log_mass'].mean()
log_mass_std = traits_df_complete['log_mass'].std()
traits_df_complete['cp_std'] = (traits_df_complete['cp'] - cp_mean) / cp_std if cp_std != 0 else traits_df_complete['cp']
traits_df_complete['log_mass_std'] = (traits_df_complete['log_mass'] - log_mass_mean) / log_mass_std if log_mass_std != 0 else traits_df_complete['log_mass']

# Trait distance matrix for RaoQ
trait_cols = ['cp_std', 'log_mass_std']
D_traits = squareform(pdist(traits_df_complete[trait_cols], metric='euclidean'))

# RaoQ per sample
RaoQ_series = pd.Series(np.nan, index=abundance_df.index)
for i in range(len(abundance_df)):
    p_vector = p_g_df_fd.iloc[i].values
    p_sum = np.sum(p_vector)
    if p_sum > 0:
        p_norm = p_vector / p_sum
        RaoQ_series[i] = np.dot(p_norm, np.dot(D_traits, p_norm))

# FRic, FEve, FDiv per sample
FRic_series = pd.Series(np.nan, index=abundance_df.index)
FEve_series = pd.Series(np.nan, index=abundance_df.index)
FDiv_series = pd.Series(np.nan, index=abundance_df.index)
for i in range(len(abundance_df_fd)):
    abund_row = abundance_df_fd.iloc[i]
    mask_present = abund_row > 0
    if mask_present.sum() < 3:  # Need at least 3 points for hull in 2D
        continue
    present_gen = np.array(genera_complete)[mask_present]
    points = traits_df_complete.loc[present_gen, trait_cols].values
    p = (abund_row[mask_present] / abund_row.sum()).values
    
    # FRic: convex hull volume (area in 2D)
    try:
        hull = ConvexHull(points)
        FRic_series[i] = hull.volume
    except:
        FRic_series[i] = np.nan
    
    # FEve
    dist_mat = squareform(pdist(points, 'euclidean'))
    G = nx.complete_graph(len(points))
    for u in range(len(points)):
        for v in range(u+1, len(points)):
            G.edges[u,v]['weight'] = dist_mat[u,v]
    mst = nx.minimum_spanning_tree(G)
    EW = []
    for u, v, d in mst.edges(data=True):
        w_sum = p[u] + p[v]
        if w_sum > 0:
            EW.append(d['weight'] / w_sum)
    if len(EW) == 0:
        continue
    sum_EW = sum(EW)
    PEW = [ew / sum_EW for ew in EW]
    S = len(points)
    min_pew = 1 / (S - 1)
    FEve_series[i] = (sum(min(pew, min_pew) for pew in PEW) - min_pew) / (1 - min_pew)
    
    # FDiv
    vertices = points[hull.vertices]
    G_v = np.mean(vertices, axis=0)
    dG_i = np.sqrt(np.sum((points - G_v)**2, axis=1))
    dG = np.mean(dG_i)
    delta_d = np.sum(p * (dG_i - dG))
    delta_abs_d = np.sum(p * np.abs(dG_i - dG))
    if delta_abs_d + dG > 0:
        FDiv_series[i] = (delta_d + dG) / (delta_abs_d + dG)

# ---- Beta diversity partitioning ----
n_samples = len(abundance_df)
bray_repl_matrix = np.zeros((n_samples, n_samples))
bray_rich_matrix = np.zeros((n_samples, n_samples))
for i in range(n_samples):
    for j in range(i+1, n_samples):
        x1 = abundance_df.iloc[i].values
        x2 = abundance_df.iloc[j].values
        min_x = np.minimum(x1, x2)
        A = np.sum(min_x)
        B = np.sum(x1 - min_x)
        C = np.sum(x2 - min_x)
        total_D_denominator = 2 * A + B + C
        minBC = min(B, C)
        repl = safe_div((2 * minBC), total_D_denominator)
        rich = safe_div(np.abs(B - C), total_D_denominator)
        bray_repl_matrix[i, j] = bray_repl_matrix[j, i] = repl
        bray_rich_matrix[i, j] = bray_rich_matrix[j, i] = rich
bray_repl_df = pd.DataFrame(bray_repl_matrix, index=labels, columns=labels)
bray_rich_df = pd.DataFrame(bray_rich_matrix, index=labels, columns=labels)

# ---- Collect outputs ----
out_df = data_df[meta_cols].copy()
out_df['Total_N'] = total_N_series
out_df['Richness_S_genera'] = S_series
out_df["Shannon_H"] = H_series
out_df["Evenness_J"] = J_series
out_df["Simpson_D"] = D_series
out_df["Gini_Simpson"] = Gini_Simpson_series
out_df["Maturity_Index_MI"] = MI_series
out_df["Plant_Parasite_Index_PPI"] = PPI_series
out_df["Enrich_Fungal_Contribution_Perc"] = Enrich_Fungal_Contribution_Perc_series
out_df["Enrichment_Index_EI"] = EI_series
out_df["Structure_Index_SI"] = SI_series
out_df["Basal_Index_BI"] = BI_series
out_df["Wasilewska_Index_WI"] = WI_series
out_df["Nematode_Channel_Ratio_NCR"] = NCR_series
out_df["Trophic_Diversity_TD"] = TD_series
out_df["Trophic_Shannon_H"] = H_trophic_series
out_df["Trophic_Evenness_J"] = J_trophic_series
out_df["Functional_Diversity_FD"] = FD_series
out_df["Species_Richness_Index_SRI"] = SRI_series
out_df["Mass_Weighted_Mean_ug"] = Mass_Weighted_Mean_ug_series
out_df["Mass_Missing_Prop"] = Mass_Missing_Prop_series
out_df["Dominant_Habitat"] = Dominant_Habitat_series
for col, series in habitat_props.items():
    out_df[col] = series
out_df['Maturity_Index_2_5'] = MI25_series
out_df['CWM_cp'] = CWM_cp_series
out_df['RaoQ'] = RaoQ_series
out_df['FRic'] = FRic_series
out_df['FEve'] = FEve_series
out_df['FDiv'] = FDiv_series

# ---- Add trophic proportions ----
for tg in trophic_groups:
    out_df[f'Prop_{tg.capitalize()}'] = safe_div(troph_counts[tg], total_N_series)

# create a mass lookup sheet to write (original bm_df but normalized columns)
mass_lookup = bm_df.copy()
# also produce a match log DataFrame
match_log_df = pd.DataFrame(match_log, columns=['Data_genus', 'Matched_bodymass_genus', 'match_type'])

# Save to Excel
with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer:
    out_df.to_excel(writer, sheet_name='Indices', index=False)
    # write also the original data (cleaned) for reference
    data_df.to_excel(writer, sheet_name='Original_data', index=False)
    mass_lookup.to_excel(writer, sheet_name='Mass_lookup', index=False)
    match_log_df.to_excel(writer, sheet_name='Match_log', index=False)
    bray_df.to_excel(writer, sheet_name='Bray_Curtis_Matrix')
    jaccard_df.to_excel(writer, sheet_name='Jaccard_Matrix')
    if not indval_df.empty:
        indval_df.to_excel(writer, sheet_name='Indicator_Species', index=False)
    bray_repl_df.to_excel(writer, sheet_name='Bray_Repl_Matrix')
    bray_rich_df.to_excel(writer, sheet_name='Bray_Rich_Matrix')

print("Done. Output written to:", output_file)
print("Match summary: total genera in data =", len(genus_cols),
      ", exact matches =", sum(1 for m in match_log if m[2]=='exact'),
      ", fuzzy matches =", sum(1 for m in match_log if m[2]=='fuzzy'),
      ", no matches =", sum(1 for m in match_log if m[2]=='no_match'))