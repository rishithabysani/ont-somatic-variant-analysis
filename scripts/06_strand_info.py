#Strand_info from ClairS-TO output 

python << 'EOF'
import pandas as pd
import subprocess

vcf_path = "/path/pass_somatic.vcf.gz"
anno_tsv = "/path/annotated_somatic_vep.tsv"
out_path = "/path/clairS_strandinfo.xlsx"

print("Extracting from pass_somatic.vcf.gz...")
cmd = (
    "bcftools query -f "
    "'%CHROM\\t%POS\\t%REF\\t%ALT\\t[%DP]\\t[%AD]\\t[%AF]\\t"
    "%INFO/FAU\\t%INFO/FCU\\t%INFO/FGU\\t%INFO/FTU\\t"
    "%INFO/RAU\\t%INFO/RCU\\t%INFO/RGU\\t%INFO/RTU\\n' "
    + vcf_path
)
out = subprocess.run(cmd, shell=True, capture_output=True, text=True)
if out.returncode != 0:
    print("bcftools stderr:", out.stderr)
    raise SystemExit("bcftools query failed")

rows = []
for line in out.stdout.strip().split('\n'):
    if not line:
        continue
    f = line.split('\t')
    if len(f) < 15:
        continue
    chrom, pos, ref, alt, dp, ad, af = f[0], f[1], f[2], f[3], f[4], f[5], f[6]
    fau, fcu, fgu, ftu = f[7], f[8], f[9], f[10]
    rau, rcu, rgu, rtu = f[11], f[12], f[13], f[14]
    rows.append({
        'CHROM': chrom, 'POS': int(pos), 'REF': ref, 'ALT': alt,
        'DP': dp, 'AD': ad, 'AF': af,
        'FAU': fau, 'FCU': fcu, 'FGU': fgu, 'FTU': ftu,
        'RAU': rau, 'RCU': rcu, 'RGU': rgu, 'RTU': rtu,
    })

df = pd.DataFrame(rows)
print(f"Total variants extracted: {len(df)}")

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
F_COL = {'A': 'FAU', 'C': 'FCU', 'G': 'FGU', 'T': 'FTU'}
R_COL = {'A': 'RAU', 'C': 'RCU', 'G': 'RGU', 'T': 'RTU'}

def build_row(row):
    ref, alt = row['REF'].upper(), row['ALT'].upper()
    fs = f"A={row['FAU']},C={row['FCU']},G={row['FGU']},T={row['FTU']}"
    rs_raw = f"A={row['RAU']},C={row['RCU']},G={row['RGU']},T={row['RTU']}"
    rs_revcomp = f"A={row['RTU']},C={row['RGU']},G={row['RCU']},T={row['RAU']}"

    if len(ref) == 1 and len(alt) == 1 and ref in COMP and alt in COMP:
        fwd_sub = f"{ref}>{alt}"
        rev_sub = f"{COMP[ref]}>{COMP[alt]}"
        fwd_count = pd.to_numeric(row[F_COL[alt]], errors='coerce')
        rev_count = pd.to_numeric(row[R_COL[alt]], errors='coerce')
    else:
        fwd_sub = rev_sub = None
        fwd_count = rev_count = None

    return pd.Series([fs, rs_raw, rs_revcomp, fwd_sub, fwd_count, rev_sub, rev_count])

df[['FS', 'RS_raw', 'RS_revcomp', 'FWD_sub', 'FWD_count', 'REV_sub', 'REV_count']] = df.apply(build_row, axis=1)

print("Merging VEP annotation...")
anno = pd.read_csv(anno_tsv, sep='\t', low_memory=False)
anno_cols = ['CHROM', 'START', 'REF', 'ALT', 'Consequence', 'SYMBOL', 'rsid']
anno_cols = [c for c in anno_cols if c in anno.columns]
anno_sub = anno[anno_cols].rename(columns={'START': 'POS'}).drop_duplicates(subset=['CHROM', 'POS', 'REF', 'ALT'])

df = df.merge(anno_sub, on=['CHROM', 'POS', 'REF', 'ALT'], how='left')

cols = ['CHROM', 'POS', 'REF', 'ALT', 'DP', 'AD', 'AF', 'FS', 'RS_raw', 'RS_revcomp',
        'FWD_sub', 'FWD_count', 'REV_sub', 'REV_count', 'Consequence', 'SYMBOL', 'rsid']
for c in cols:
    if c not in df.columns:
        df[c] = None
df = df[cols]

df['DP_num'] = pd.to_numeric(df['DP'], errors='coerce')
df['AF_num'] = pd.to_numeric(df['AF'], errors='coerce')
df_dp15_03 = df[(df['DP_num'] >= 15) & (df['AF_num'] < 0.3)].drop(columns=['DP_num', 'AF_num']).reset_index(drop=True)
df_all = df.drop(columns=['DP_num', 'AF_num'])

print(f"All_somatic: {len(df_all)}")
print(f"DP15_0.3: {len(df_dp15_03)}")

with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
    df_all.to_excel(writer, sheet_name="All_somatic", index=False)
    df_dp15_03.to_excel(writer, sheet_name="DP15_0.3", index=False)

print(f"\nSaved: {out_path}")
EOF


