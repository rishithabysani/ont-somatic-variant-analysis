#Alt allele depth based Ts/Tv caclculation for Haplotypecaller

python << 'EOF'
import pandas as pd
import subprocess

vcf_path = "/path/sample.haplotypecaller.vcf.gz"
outpath = "/path/haplo_substitution_altdepth.xlsx"

VALID_BASES = {'A', 'C', 'G', 'T'}
TRANSITIONS = {('A','G'), ('G','A'), ('C','T'), ('T','C')}
all_subs_list = ['A>C','A>G','A>T','C>A','C>G','C>T',
                  'G>A','G>C','G>T','T>A','T>C','T>G']

print("Extracting SNPs with AD info...")
cmd = (
    f"bcftools view -v snps {vcf_path} | "
    r"bcftools query -f '%REF\t%ALT\t[%AD]\n'"
)
out = subprocess.run(cmd, shell=True, capture_output=True, text=True)
if out.returncode != 0:
    print("stderr:", out.stderr)
    raise SystemExit("bcftools failed")

expanded_rows = []
n_sites = 0
n_skipped_alleles = 0
n_invalid_base = 0

for line in out.stdout.strip().split('\n'):
    if not line:
        continue
    f = line.split('\t')
    if len(f) < 3:
        continue
    ref, alt_field, ad_field = f[0], f[1], f[2]
    n_sites += 1

    alts = alt_field.split(',')
    ads = ad_field.split(',')

    if len(ads) != len(alts) + 1:
        n_skipped_alleles += len(alts)
        continue

    for i, alt in enumerate(alts):
        ref_u, alt_u = ref.upper(), alt.upper()
        if len(ref_u) != 1 or len(alt_u) != 1:
            n_skipped_alleles += 1
            continue
        if ref_u not in VALID_BASES or alt_u not in VALID_BASES:
            n_invalid_base += 1
            continue  # e.g. 'N' -- ambiguous base, exclude entirely from Ts/Tv and substitution counts
        try:
            alt_ad = int(ads[i + 1])
        except ValueError:
            n_skipped_alleles += 1
            continue
        expanded_rows.append({'REF': ref_u, 'ALT': alt_u, 'ALT_AD': alt_ad})

df_simple = pd.DataFrame(expanded_rows)
print(f"Total SNP sites processed: {n_sites}")
print(f"Valid single-base substitution alleles: {len(df_simple)}")
print(f"Skipped (AD/ALT mismatch): {n_skipped_alleles}")
print(f"Excluded (non-ACGT base, e.g. N): {n_invalid_base}")

df_simple['Substitution'] = df_simple['REF'] + '>' + df_simple['ALT']
df_simple['is_ts'] = df_simple.apply(lambda r: (r['REF'], r['ALT']) in TRANSITIONS, axis=1)

summary_rows = []
for sub in all_subs_list:
    sub_df = df_simple[df_simple['Substitution'] == sub]
    summary_rows.append({
        'Substitution': sub,
        'n_variants': len(sub_df),
        'Total_ALT_allele_depth': int(sub_df['ALT_AD'].sum()),
    })

df_summary = pd.DataFrame(summary_rows)
grand_n = df_summary['n_variants'].sum()
grand_altad = df_summary['Total_ALT_allele_depth'].sum()
df_summary.loc[len(df_summary)] = ['TOTAL', grand_n, grand_altad]

print("\n" + "="*60)
print("SUBSTITUTION TOTALS (ALT-allele read depth, multiallelic included)")
print("="*60)
print(df_summary.to_string(index=False))
print(f"\n[validation] grand_n ({grand_n}) should equal len(df_simple) ({len(df_simple)}): "
      f"{'PASS' if grand_n == len(df_simple) else 'FAIL'}")

ts_n = int(df_simple[df_simple['is_ts']].shape[0])
tv_n = int(df_simple[~df_simple['is_ts']].shape[0])
ts_altad = int(df_simple[df_simple['is_ts']]['ALT_AD'].sum())
tv_altad = int(df_simple[~df_simple['is_ts']]['ALT_AD'].sum())

print("\n" + "="*60)
print("TS/TV -- STANDARD (per-variant-count)")
print("="*60)
print(f"Transition alleles: {ts_n}   Transversion alleles: {tv_n}")
print(f"Ts/Tv (variant count): {ts_n/tv_n:.4f}")
print("(compare to bcftools stats TSTV = 2.03)")

print("\n" + "="*60)
print("TS/TV -- ALT-ALLELE-DEPTH-WEIGHTED")
print("="*60)
print(f"Ts ALT depth: {ts_altad}   Tv ALT depth: {tv_altad}")
print(f"Ts/Tv (ALT-depth-weighted): {ts_altad/tv_altad:.4f}")

with pd.ExcelWriter(outpath, engine="openpyxl") as writer:
    df_summary.to_excel(writer, sheet_name="substitution_altdepth", index=False)

print(f"\nSaved: {outpath}")
EOF
