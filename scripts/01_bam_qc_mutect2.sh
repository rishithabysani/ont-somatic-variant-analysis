#BAM QC

samtools flagstat sample.sorted.bam
NanoStat --bam sample.sorted.bam
longreadsum bam   -i sample.sorted.bam   -o longreadsum_bam_qc   -t 4

#Mutect2

gatk Mutect2   -R /path/hg38.fa   -I /path/sample.sorted.bam    -tumor sample_tumor   --germline-resource /path/mutect/af-only-gnomad.hg38.vcf.gz   --panel-of-normals /path/1000g_pon.hg38.vcf.gz   -O /path/sample_unfiltered.vcf.gz
gatk FilterMutectCalls   -R /path/hg38.fa   -V /path/sample_unfiltered.vcf.gz   -O /path/sample_filtered.vcf.gz

#Retaining only PASS vaeiants
bcftools view -f PASS \
   /path/sample_filtered.vcf.gz \
  -Oz -o /path/sample_PASS.vcf.gz
vep \
   -i /path/sample_PASS.vcf.gz\
   -o /path/sample_PASS_VEP.hg38.vcf.gz \
   --vcf \
   --compress_output bgzip \
   --offline \
   --dir_cache /path/ensembl-vep \
   --check_existing \
   --assembly GRCh38 \
   --symbol \
   --everything \
   --fork 4

#Extracting specific columns from the file

bcftools +split-vep \
  -s worst \
  -d \
  -f '%CHROM\t%POS\t%POS\t%REF\t%ALT\t%Consequence\t%IMPACT\t[%DP]\t[%AD]\t[%AF]\t%SYMBOL\t%Existing_variation\t%SIFT\t%PolyPhen\n' \
  sample_PASS_VEP.hg38.vcf.gz \
  > sample_extracted.tsv
  
  #Retaining variants with DP>=15
  python3.7 << 'EOF'
import pandas as pd

tsv_path = "/path/sample_extracted.tsv"
out_path = "/path/sample_DP15_filtered.xlsx"

df = pd.read_csv(tsv_path, sep='\t', header=None,
                  names=['CHROM', 'START', 'END', 'REF', 'ALT', 'Consequence', 'IMPACT',
                         'DP', 'AD', 'AF', 'SYMBOL', 'rsid', 'SIFT', 'PolyPhen'])

print(f"Total variants (pre-DP-filter): {len(df)}")

df['DP'] = pd.to_numeric(df['DP'], errors='coerce')
df_filtered = df[df['DP'] >= 15].reset_index(drop=True)
print(f"Variants with DP>=15: {len(df_filtered)}")

df_filtered.to_excel(out_path, index=False)
print(f"Saved: {out_path}")
EOF
