 #Merging both phasing and strand info to the BED DP>=15&0.3 sheet
 
python << 'EOF'
import pandas as pd
import re
import subprocess

main_path = "/path/annotated_somatic_vep_full_nogermline.xlsx"
CANDIDATE_SHEET = "DP15_0.3bed"
strand_path = "/path/clairS_strandinfo.xlsx"
STRAND_SHEET_NAME = "DP15_0.3"
lp_vcf = "/path/phased_prefix_control.vcf"
wh_vcf = "/path/whatshap_control.vcf.gz"
NEW_SHEET_NAME = "DP15_0.3bed_phasing_strand"

def find_col(df, patterns):
    cols = list(df.columns)
    for pat in patterns:
        for c in cols:
            if re.fullmatch(pat, str(c).strip(), flags=re.IGNORECASE):
                return c
    return None

print("Loading main workbook...")
all_sheets = pd.read_excel(main_path, sheet_name=None, engine="openpyxl")
print("Sheets found:", list(all_sheets.keys()))
cand = all_sheets[CANDIDATE_SHEET].copy()
print(f"Candidates in '{CANDIDATE_SHEET}': {len(cand)}")

chrom_col = find_col(cand, [r"#?chrom(osome)?"])
pos_col   = find_col(cand, [r"pos(ition)?", r"start"])
ref_col   = find_col(cand, [r"ref(_?allele)?"])
alt_col   = find_col(cand, [r"alt(_?allele)?"])
print(f"Detected -> CHROM:{chrom_col} POS:{pos_col} REF:{ref_col} ALT:{alt_col}")
if not all([chrom_col, pos_col, ref_col, alt_col]):
    raise SystemExit(f"Could not detect columns: {list(cand.columns)}")

cand['CHROM_n'] = cand[chrom_col].astype(str).str.replace("^chr", "", regex=True).str.strip()
cand['POS_n'] = pd.to_numeric(cand[pos_col], errors='coerce')
cand = cand.dropna(subset=['POS_n'])
cand['POS_n'] = cand['POS_n'].astype(int)
cand['REF_n'] = cand[ref_col].astype(str).str.strip().str.upper()
cand['ALT_n'] = cand[alt_col].astype(str).str.strip().str.upper()
cand['KEY'] = cand['CHROM_n'] + "_" + cand['POS_n'].astype(str) + "_" + cand['REF_n'] + "_" + cand['ALT_n']

def load_phased_vcf(path):
    variants = {}
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue
            chrom, pos, ref, alt = fields[0], fields[1], fields[3], fields[4]
            fmt = fields[8].split(':')
            smp = fields[9].split(':')
            fmt_dict = dict(zip(fmt, smp))
            gt = fmt_dict.get('GT', './.')
            ps = fmt_dict.get('PS', '.')
            chrom_n = chrom.replace("chr", "")
            key = f"{chrom_n}_{pos}_{ref}_{alt}"
            variants[key] = {'GT': gt, 'PS': ps, 'phased': '|' in gt}
    return variants

print("\nLoading full-sample longphase output...")
lp = load_phased_vcf(lp_vcf)
print(f"longphase records: {len(lp)}")

print("Loading full-sample whatshap output...")
cmd = r"""bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%PS]\n' """ + wh_vcf
out = subprocess.run(cmd, shell=True, capture_output=True, text=True)
if out.returncode != 0:
    print("bcftools stderr:", out.stderr)
    raise SystemExit("bcftools query failed on whatshap VCF")

wh = {}
for line in out.stdout.strip().split('\n'):
    if not line:
        continue
    f = line.split('\t')
    if len(f) < 6:
        continue
    chrom, pos, ref, alt, gt, ps = f[0], f[1], f[2], f[3], f[4], f[5]
    chrom_n = chrom.replace("chr", "")
    key = f"{chrom_n}_{pos}_{ref}_{alt}"
    wh[key] = {'GT': gt, 'PS': ps, 'phased': '|' in gt}
print(f"whatshap records: {len(wh)}")

print(f"\nLoading strand sheet '{STRAND_SHEET_NAME}'...")
strand = pd.read_excel(strand_path, sheet_name=STRAND_SHEET_NAME, engine="openpyxl")
strand['CHROM_n'] = strand['CHROM'].astype(str).str.replace("^chr", "", regex=True).str.strip()
strand['POS_n'] = pd.to_numeric(strand['POS'], errors='coerce')
strand = strand.dropna(subset=['POS_n'])
strand['POS_n'] = strand['POS_n'].astype(int)
strand['REF_n'] = strand['REF'].astype(str).str.strip().str.upper()
strand['ALT_n'] = strand['ALT'].astype(str).str.strip().str.upper()
strand['KEY'] = strand['CHROM_n'] + "_" + strand['POS_n'].astype(str) + "_" + strand['REF_n'] + "_" + strand['ALT_n']

strand_cols = ['KEY', 'DP', 'AD', 'AF', 'FS', 'RS_raw', 'RS_revcomp', 'FWD_sub', 'FWD_count', 'REV_sub', 'REV_count']
strand_cols = [c for c in strand_cols if c in strand.columns]
strand_info = strand[strand_cols].drop_duplicates(subset='KEY').set_index('KEY')

def lp_lookup(key, field):
    return lp.get(key, {'GT':'not_in_vcf','PS':'.','phased':False})[field]
def wh_lookup(key, field):
    return wh.get(key, {'GT':'not_in_vcf','PS':'.','phased':False})[field]

cand['LP_GT'] = cand['KEY'].apply(lambda k: lp_lookup(k, 'GT'))
cand['LP_PS'] = cand['KEY'].apply(lambda k: lp_lookup(k, 'PS'))
cand['LP_phased'] = cand['KEY'].apply(lambda k: lp_lookup(k, 'phased'))

cand['WH_GT'] = cand['KEY'].apply(lambda k: wh_lookup(k, 'GT'))
cand['WH_PS'] = cand['KEY'].apply(lambda k: wh_lookup(k, 'PS'))
cand['WH_phased'] = cand['KEY'].apply(lambda k: wh_lookup(k, 'phased'))

def concordance(row):
    if not row['LP_phased'] and not row['WH_phased']:
        return 'both_unphased'
    if row['LP_phased'] and not row['WH_phased']:
        return 'longphase_only'
    if row['WH_phased'] and not row['LP_phased']:
        return 'whatshap_only'
    return 'both_phased_concordant' if row['LP_GT'] == row['WH_GT'] else 'both_phased_discordant'

cand['concordance'] = cand.apply(concordance, axis=1)

merged = cand.merge(strand_info, on='KEY', how='left', suffixes=('', '_strand'))

def strand_status(row):
    fwd = row.get('FWD_count')
    rev = row.get('REV_count')
    if pd.isna(fwd) or pd.isna(rev):
        return 'not_matched'
    fwd_present = fwd > 0
    rev_present = rev > 0
    if fwd_present and rev_present:
        return 'both_strands'
    elif fwd_present:
        return 'fwd_only'
    elif rev_present:
        return 'rev_only'
    return 'neither_strand'

merged['strand_status'] = merged.apply(strand_status, axis=1)

print(f"\n=== Summary across {len(merged)} DP15_0.3bed candidates ===")
print("\nPhasing concordance:")
print(merged['concordance'].value_counts().to_string())
print("\nStrand support:")
print(merged['strand_status'].value_counts().to_string())

final = merged.drop(columns=['CHROM_n', 'POS_n', 'REF_n', 'ALT_n', 'KEY'])

with pd.ExcelWriter(main_path, engine="openpyxl") as writer:
    for name, df in all_sheets.items():
        if name == NEW_SHEET_NAME:
            continue
        df.to_excel(writer, sheet_name=name[:31], index=False)
    final.to_excel(writer, sheet_name=NEW_SHEET_NAME[:31], index=False)

print(f"\nSaved back to: {main_path}")
print(f"Sheet '{NEW_SHEET_NAME}' updated using {strand_path}")
EOF
