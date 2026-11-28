#Removing germline overlap from the ClairS-TO data

python << 'EOF'
import pandas as pd
import re

f_haplo  = "/path/sample_germline_DP15_VEP.tsv"
f_clairs = "/path/annotated_somatic_vep_full.xlsx"
f_out    = "/path/annotated_somatic_vep_full_nogermline.xlsx"
CLAIRS_SHEET_IDX = 1  # 'DP15' sheet

def find_col(df, patterns):
    cols = list(df.columns)
    for pat in patterns:
        for c in cols:
            if re.fullmatch(pat, str(c).strip(), flags=re.IGNORECASE):
                return c
    return None

def make_key_series(df):
    chrom_col = find_col(df, [r"#?chrom(osome)?"])
    pos_col   = find_col(df, [r"pos(ition)?", r"start"])
    ref_col   = find_col(df, [r"ref(_?allele)?"])
    alt_col   = find_col(df, [r"alt(_?allele)?"])
    if not all([chrom_col, pos_col, ref_col, alt_col]):
        raise SystemExit(f"Could not auto-detect columns: {list(df.columns)}")
    chrom = df[chrom_col].astype(str).str.replace("^chr", "", regex=True).str.strip()
    pos   = pd.to_numeric(df[pos_col], errors="coerce")
    ref   = df[ref_col].astype(str).str.strip().str.upper()
    alt   = df[alt_col].astype(str).str.strip().str.upper()
    return chrom + "_" + pos.astype("Int64").astype(str) + "_" + ref + "_" + alt

print("Loading haplo (germline)...")
df_haplo = pd.read_csv(f_haplo, sep="\t", low_memory=False)
haplo_keys = set(make_key_series(df_haplo))
print(f"haplo variants: {len(haplo_keys)}")

print("\nLoading all sheets of annotated_somatic_vep_full.xlsx...")
all_sheets = pd.read_excel(f_clairs, sheet_name=None, engine="openpyxl")
sheet_names = list(all_sheets.keys())
target_sheet_name = sheet_names[CLAIRS_SHEET_IDX]
print(f"Target sheet: '{target_sheet_name}'")

df_target = all_sheets[target_sheet_name].copy()
target_keys = make_key_series(df_target)

is_germline = target_keys.isin(haplo_keys)
print(f"\nRows before filtering: {len(df_target)}")
print(f"Germline-overlapping rows removed: {is_germline.sum()}")

df_result = df_target[~is_germline].reset_index(drop=True)
print(f"Remaining: {len(df_result)}")

with pd.ExcelWriter(f_out, engine="openpyxl") as writer:
    for name, df in all_sheets.items():
        df.to_excel(writer, sheet_name=name[:31], index=False)
    result_sheet_name = (target_sheet_name + "_noGermline")[:31]
    df_result.to_excel(writer, sheet_name=result_sheet_name, index=False)

print(f"\nSaved: {f_out}")
print(f"New sheet added: '{result_sheet_name}'")
EOF
