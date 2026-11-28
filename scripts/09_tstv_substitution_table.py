#Ts/Tv ratio script

#For DP15_BED gene variants of 0.3AF 

python << 'EOF'
import pandas as pd
import python_calamine
from openpyxl import Workbook
from openpyxl.styles import Font

TRANSITIONS = {('A','G'), ('G','A'), ('C','T'), ('T','C')}
all_subs_list = ['A>C','A>G','A>T','C>A','C>G','C>T',
                  'G>A','G>C','G>T','T>A','T>C','T>G']

path = "/path/annotated_somatic_vep_full_nogermline.xlsx"
sheet_name = "DP15_0.3bed_phasing_strand"

idx = python_calamine.get_sheet_names(path).index(sheet_name)
data = python_calamine.get_sheet_data(path, idx)
header = data[0]
rows = data[1:]
df = pd.DataFrame(rows, columns=header)
df = df.loc[:, [c for c in df.columns if c != '']]

print("Total rows: {}".format(len(df)))

df['FWD_count'] = pd.to_numeric(df['FWD_count'], errors='coerce')
df['REV_count'] = pd.to_numeric(df['REV_count'], errors='coerce')

is_snv = df['FWD_sub'].notna() & (df['FWD_sub'].astype(str).str.strip() != '')
df_snv = df[is_snv].copy()
df_snv['FWD_count'] = df_snv['FWD_count'].fillna(0)
df_snv['REV_count'] = df_snv['REV_count'].fillna(0)

n_excluded = len(df) - len(df_snv)
print("SNV rows: {}  (excluded {} non-SNV/blank rows)".format(len(df_snv), n_excluded))

# : Read-count-weighted Ts/Tv
ts_reads = tv_reads = 0
ts_variants = tv_variants = 0

for _, row in df_snv.iterrows():
    ref, alt = str(row['REF']).upper(), str(row['ALT']).upper()
    if len(ref) != 1 or len(alt) != 1:
        continue
    total_reads = row['FWD_count'] + row['REV_count']
    is_ts = (ref, alt) in TRANSITIONS
    if is_ts:
        ts_reads += total_reads
        ts_variants += 1
    else:
        tv_reads += total_reads
        tv_variants += 1

ratio_reads = ts_reads / tv_reads if tv_reads else float('nan')
ratio_variants = ts_variants / tv_variants if tv_variants else float('nan')
direct_sum = df_snv['FWD_count'].sum() + df_snv['REV_count'].sum()

print("\n" + "="*60)
print("TS/TV -- STANDARD (per-variant-count)")
print("="*60)
print("Transition variants: {}".format(ts_variants))
print("Transversion variants: {}".format(tv_variants))
print("Ts/Tv ratio (variant count): {:.4f}".format(ratio_variants))

print("\n" + "="*60)
print("TS/TV -- READ-WEIGHTED (row-paired)")
print("="*60)
print("Ts reads: {}   Tv reads: {}   Ts/Tv (read-weighted): {:.4f}".format(
    int(ts_reads), int(tv_reads), ratio_reads))
print("Direct FWD+REV sum: {}   Ts+Tv sum: {}   Match: {}".format(
    int(direct_sum), int(ts_reads+tv_reads),
    "YES" if abs(direct_sum - (ts_reads+tv_reads)) < 0.01 else "NO"))

#  Substitution x Consequence bucket-matched breakdown 
df_snv['Consequence_clean'] = df_snv['Consequence'].fillna('unknown').apply(
    lambda x: str(x).split('&')[0] if x else 'unknown'
)

output_rows = []
sub_totals = {}

for sub in all_subs_list:
    fwd_rows = df_snv[df_snv['FWD_sub'] == sub]
    rev_rows = df_snv[df_snv['REV_sub'] == sub]
    fwd_total = fwd_rows['FWD_count'].sum()
    rev_total = rev_rows['REV_count'].sum()
    n_var = len(fwd_rows) + len(rev_rows)
    sub_totals[sub] = {'n_variants': n_var, 'FWD': fwd_total, 'REV': rev_total,
                        'Combined': fwd_total+rev_total}

    csq_combined = {}
    for _, r in fwd_rows.iterrows():
        csq = r['Consequence_clean']
        csq_combined.setdefault(csq, {'n_variants':0,'FWD_count':0,'REV_count':0})
        csq_combined[csq]['n_variants'] += 1
        csq_combined[csq]['FWD_count'] += r['FWD_count']
    for _, r in rev_rows.iterrows():
        csq = r['Consequence_clean']
        csq_combined.setdefault(csq, {'n_variants':0,'FWD_count':0,'REV_count':0})
        csq_combined[csq]['n_variants'] += 1
        csq_combined[csq]['REV_count'] += r['REV_count']

    for csq, vals in sorted(csq_combined.items(), key=lambda x: -x[1]['n_variants']):
        output_rows.append({'Substitution': sub, 'Consequence': csq,
            'n_variants': vals['n_variants'], 'FWD_count': vals['FWD_count'],
            'REV_count': vals['REV_count'],
            'Total_read_count': vals['FWD_count']+vals['REV_count']})
    output_rows.append({'Substitution': sub, 'Consequence': 'TOTAL',
        'n_variants': n_var, 'FWD_count': fwd_total, 'REV_count': rev_total,
        'Total_read_count': fwd_total+rev_total})

df_display = pd.DataFrame(output_rows)

print("\n" + "="*70)
print("SUBSTITUTION TOTALS (bucket-matched)")
print("="*70)
print("{:<6} {:>10} {:>10} {:>10} {:>12}".format("Sub","n_var","FWD","REV","Combined"))
grand_n = grand_fwd = grand_rev = 0
for sub in all_subs_list:
    t = sub_totals[sub]
    print("{:<6} {:>10} {:>10} {:>10} {:>12}".format(
        sub, t['n_variants'], int(t['FWD']), int(t['REV']), int(t['Combined'])))
    grand_n += t['n_variants']; grand_fwd += t['FWD']; grand_rev += t['REV']
print("{:<6} {:>10} {:>10} {:>10} {:>12}".format(
    "TOTAL", grand_n, int(grand_fwd), int(grand_rev), int(grand_fwd+grand_rev)))

print("\n[validation] grand_n={} expected(2x{})={} -> {}".format(
    grand_n, len(df_snv), 2*len(df_snv), "PASS" if grand_n == 2*len(df_snv) else "FAIL"))

outpath = "/path/control_DP15_0.3bed_substitution_consequence.xlsx"
wb = Workbook()
ws = wb.active
ws.title = "substitution_consequence"
arial = Font(name='Arial', size=10)
bold_font = Font(name='Arial', size=10, bold=True)

for c_idx, col in enumerate(df_display.columns, 1):
    ws.cell(row=1, column=c_idx, value=col)
for r_idx, row in enumerate(df_display.itertuples(index=False), 2):
    for c_idx, value in enumerate(row, 1):
        cell = ws.cell(row=r_idx, column=c_idx, value=value)
        cell.font = bold_font if row.Consequence == 'TOTAL' else arial
for col in ws.iter_cols(1, ws.max_column):
    max_len = max(len(str(col[0].value)) if col[0].value else 0,
        max((len(str(c.value)) for c in col[1:] if c.value), default=0))
    ws.column_dimensions[col[0].column_letter].width = min(max_len+3, 35)

wb.save(outpath)
print("\nSaved: {}".format(outpath))
EOF


#Ts/Tv ratio script 
#For DP15_BED gene variants of 0.3AF (no-rsID)
python << 'EOF'
import pandas as pd
import python_calamine
from openpyxl import Workbook
from openpyxl.styles import Font

TRANSITIONS = {('A','G'), ('G','A'), ('C','T'), ('T','C')}
all_subs_list = ['A>C','A>G','A>T','C>A','C>G','C>T',
                  'G>A','G>C','G>T','T>A','T>C','T>G']

path = "/path/annotated_somatic_vep_full_nogermline.xlsx"
sheet_name = "no_rsid"

idx = python_calamine.get_sheet_names(path).index(sheet_name)
data = python_calamine.get_sheet_data(path, idx)
header = data[0]
rows = data[1:]
df = pd.DataFrame(rows, columns=header)
df = df.loc[:, [c for c in df.columns if c != '']]

print("Total rows: {}".format(len(df)))

df['FWD_count'] = pd.to_numeric(df['FWD_count'], errors='coerce')
df['REV_count'] = pd.to_numeric(df['REV_count'], errors='coerce')

is_snv = df['FWD_sub'].notna() & (df['FWD_sub'].astype(str).str.strip() != '')
df_snv = df[is_snv].copy()
df_snv['FWD_count'] = df_snv['FWD_count'].fillna(0)
df_snv['REV_count'] = df_snv['REV_count'].fillna(0)

n_excluded = len(df) - len(df_snv)
print("SNV rows: {}  (excluded {} non-SNV/blank rows)".format(len(df_snv), n_excluded))

# ── Metric 1: Read-count-weighted Ts/Tv, Metric 2: standard per-variant-count ──
ts_reads = tv_reads = 0
ts_variants = tv_variants = 0

for _, row in df_snv.iterrows():
    ref, alt = str(row['REF']).upper(), str(row['ALT']).upper()
    if len(ref) != 1 or len(alt) != 1:
        continue
    total_reads = row['FWD_count'] + row['REV_count']
    is_ts = (ref, alt) in TRANSITIONS
    if is_ts:
        ts_reads += total_reads
        ts_variants += 1
    else:
        tv_reads += total_reads
        tv_variants += 1

ratio_reads = ts_reads / tv_reads if tv_reads else float('nan')
ratio_variants = ts_variants / tv_variants if tv_variants else float('nan')
direct_sum = df_snv['FWD_count'].sum() + df_snv['REV_count'].sum()

print("\n" + "="*60)
print("TS/TV -- STANDARD (per-variant-count)")
print("="*60)
print("Transition variants: {}".format(ts_variants))
print("Transversion variants: {}".format(tv_variants))
print("Ts/Tv ratio (variant count): {:.4f}".format(ratio_variants))

print("\n" + "="*60)
print("TS/TV -- READ-WEIGHTED (row-paired)")
print("="*60)
print("Ts reads: {}   Tv reads: {}   Ts/Tv (read-weighted): {:.4f}".format(
    int(ts_reads), int(tv_reads), ratio_reads))
print("Direct FWD+REV sum: {}   Ts+Tv sum: {}   Match: {}".format(
    int(direct_sum), int(ts_reads+tv_reads),
    "YES" if abs(direct_sum - (ts_reads+tv_reads)) < 0.01 else "NO"))

# ── Substitution x Consequence bucket-matched breakdown ──
df_snv['Consequence_clean'] = df_snv['Consequence'].fillna('unknown').apply(
    lambda x: str(x).split('&')[0] if x else 'unknown'
)

output_rows = []
sub_totals = {}

for sub in all_subs_list:
    fwd_rows = df_snv[df_snv['FWD_sub'] == sub]
    rev_rows = df_snv[df_snv['REV_sub'] == sub]
    fwd_total = fwd_rows['FWD_count'].sum()
    rev_total = rev_rows['REV_count'].sum()
    n_var = len(fwd_rows) + len(rev_rows)
    sub_totals[sub] = {'n_variants': n_var, 'FWD': fwd_total, 'REV': rev_total,
                        'Combined': fwd_total+rev_total}

    csq_combined = {}
    for _, r in fwd_rows.iterrows():
        csq = r['Consequence_clean']
        csq_combined.setdefault(csq, {'n_variants':0,'FWD_count':0,'REV_count':0})
        csq_combined[csq]['n_variants'] += 1
        csq_combined[csq]['FWD_count'] += r['FWD_count']
    for _, r in rev_rows.iterrows():
        csq = r['Consequence_clean']
        csq_combined.setdefault(csq, {'n_variants':0,'FWD_count':0,'REV_count':0})
        csq_combined[csq]['n_variants'] += 1
        csq_combined[csq]['REV_count'] += r['REV_count']

    for csq, vals in sorted(csq_combined.items(), key=lambda x: -x[1]['n_variants']):
        output_rows.append({'Substitution': sub, 'Consequence': csq,
            'n_variants': vals['n_variants'], 'FWD_count': vals['FWD_count'],
            'REV_count': vals['REV_count'],
            'Total_read_count': vals['FWD_count']+vals['REV_count']})
    output_rows.append({'Substitution': sub, 'Consequence': 'TOTAL',
        'n_variants': n_var, 'FWD_count': fwd_total, 'REV_count': rev_total,
        'Total_read_count': fwd_total+rev_total})

df_display = pd.DataFrame(output_rows)

print("\n" + "="*70)
print("SUBSTITUTION TOTALS (bucket-matched)")
print("="*70)
print("{:<6} {:>10} {:>10} {:>10} {:>12}".format("Sub","n_var","FWD","REV","Combined"))
grand_n = grand_fwd = grand_rev = 0
for sub in all_subs_list:
    t = sub_totals[sub]
    print("{:<6} {:>10} {:>10} {:>10} {:>12}".format(
        sub, t['n_variants'], int(t['FWD']), int(t['REV']), int(t['Combined'])))
    grand_n += t['n_variants']; grand_fwd += t['FWD']; grand_rev += t['REV']
print("{:<6} {:>10} {:>10} {:>10} {:>12}".format(
    "TOTAL", grand_n, int(grand_fwd), int(grand_rev), int(grand_fwd+grand_rev)))

print("\n[validation] grand_n={} expected(2x{})={} -> {}".format(
    grand_n, len(df_snv), 2*len(df_snv), "PASS" if grand_n == 2*len(df_snv) else "FAIL"))

outpath = "/path/sample_norsid_substitution_consequence.xlsx"
wb = Workbook()
ws = wb.active
ws.title = "substitution_consequence"
arial = Font(name='Arial', size=10)
bold_font = Font(name='Arial', size=10, bold=True)

for c_idx, col in enumerate(df_display.columns, 1):
    ws.cell(row=1, column=c_idx, value=col)
for r_idx, row in enumerate(df_display.itertuples(index=False), 2):
    for c_idx, value in enumerate(row, 1):
        cell = ws.cell(row=r_idx, column=c_idx, value=value)
        cell.font = bold_font if row.Consequence == 'TOTAL' else arial
for col in ws.iter_cols(1, ws.max_column):
    max_len = max(len(str(col[0].value)) if col[0].value else 0,
        max((len(str(c.value)) for c in col[1:] if c.value), default=0))
    ws.column_dimensions[col[0].column_letter].width = min(max_len+3, 35)

wb.save(outpath)
print("\nSaved: {}".format(outpath))
EOF
