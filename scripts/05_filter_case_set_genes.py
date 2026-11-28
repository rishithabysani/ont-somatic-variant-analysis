#Retaining BED gene variants only

python << 'EOF'
import pandas as pd
import re

main_path = "/path/annotated_somatic_vep_full_nogermline.xlsx"
case_set_path = "/path/case_set.txt"    #Path for BED file genes

def find_col(df, patterns):
    cols = list(df.columns)
    for pat in patterns:
        for c in cols:
            if re.fullmatch(pat, str(c).strip(), flags=re.IGNORECASE):
                return c
    return None

print("Loading workbook...")
all_sheets = pd.read_excel(main_path, sheet_name=None, engine="openpyxl")
sheet_names = list(all_sheets.keys())
print("Sheets found:", sheet_names)

target_name = next((s for s in sheet_names if s.endswith("_noGermline")), None)
if target_name is None:
    raise SystemExit(f"Could not find a sheet ending in '_noGermline'. Sheets: {sheet_names}")
print(f"Using sheet: '{target_name}'")

df = all_sheets[target_name].copy()
symbol_col = find_col(df, [r"symbol", r"gene(_?name)?"])
print(f"Detected SYMBOL column: {symbol_col}")
if not symbol_col:
    raise SystemExit(f"No SYMBOL/gene column found. Columns: {list(df.columns)}")

with open(case_set_path) as f:
    gene_set = set(l.strip().upper() for l in f if l.strip())
print(f"Gene symbols loaded from case_set.txt: {len(gene_set)}")

df['in_case_set'] = df[symbol_col].astype(str).str.strip().str.upper().isin(gene_set)
n_in = df['in_case_set'].sum()
print(f"\nVariants in case_set: {n_in} / {len(df)}")

df_bedgenes = df[df['in_case_set']].drop(columns=['in_case_set']).reset_index(drop=True)

bedgenes_sheet_name = (target_name + "_bedgenes")[:31]
with pd.ExcelWriter(main_path, engine="openpyxl") as writer:
    for name, sheet_df in all_sheets.items():
        sheet_df.to_excel(writer, sheet_name=name[:31], index=False)
    df_bedgenes.to_excel(writer, sheet_name=bedgenes_sheet_name, index=False)

print(f"\nSaved back to: {main_path}")
print(f"New sheet added: '{bedgenes_sheet_name}'")
EOF
