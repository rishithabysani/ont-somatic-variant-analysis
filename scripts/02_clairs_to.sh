#ClairS-TO script

mkdir -p ${CONDA_PREFIX}/bin/clairs-to_models
wget http://www.bio8.cs.hku.hk/clairs-to/models/clairs-to_models.tar.gz
tar -zxvf clairs-to_models.tar.gz -C ${CONDA_PREFIX}/bin/clairs-to_models/
wget http://www.bio8.cs.hku.hk/clairs-to/databases/clairs-to_databases.tar.gz
pip install torch --index-url https://download.pytorch.org/whl/cpu

#Run ClairS-TO on sample 
python ./run_clairs_to \
  --tumor_bam_fn /path/sample.sorted.bam \
  --ref_fn /path/hg38.fa \
  --threads 4 \
  --platform ont_r10_dorado_sup_5khz_ssrs\
  --output_dir /path/clairs_output_control/ \

#PASS filter (SNV + indel separately)
cd /path/clairs_output_control/
zcat snv.vcf.gz | awk '$1~/^#/ || $7=="PASS"' > somatic_snv_PASS.vcf
zcat indel.vcf.gz | awk '$1~/^#/ || $7=="PASS"' > somatic_indel_PASS.vcf

# Compress + index before merging
bgzip somatic_snv_PASS.vcf
bgzip somatic_indel_PASS.vcf
tabix -p vcf somatic_snv_PASS.vcf.gz
tabix -p vcf somatic_indel_PASS.vcf.gz

# Merge SNV + indel into one sorted PASS-only VCF
bcftools concat -a somatic_snv_PASS.vcf.gz somatic_indel_PASS.vcf.gz | \
  bcftools sort -Oz -o pass_somatic.vcf.gz

echo "=== Total merged ===" && bcftools view -H pass_somatic.vcf.gz | wc -l
tabix -p vcf pass_somatic.vcf.gz

# VEP annotation ( on the merged file) 
vep \
  -i pass_somatic.vcf.gz \
  -o annotated_somatic_vep.vcf.gz \
  --vcf \
  --compress_output bgzip \
  --offline \
  --dir_cache /path/ensembl-vep \
  --check_existing \
  --assembly GRCh38 \
  --symbol \
  --everything \
  --fork 4
  
  #Extracted annotated variants into tsv file
  bcftools query \
  -f '%CHROM\t%POS\t%POS\t%REF\t%ALT\t%INFO/CSQ[\t%DP\t%AD\t%AF]\n' \
  annotated_somatic_vep.vcf.gz | \
awk -F'\t' '
BEGIN{
    OFS="\t";
    print "CHROM","START","END","REF","ALT","Consequence","IMPACT","DP","AD","AF","SYMBOL","rsid","SIFT","PolyPhen"
}
{
    split($6, csq, "|");
    print $1,$2,$3,$4,$5,
          csq[2],
          csq[3],
          $7,$8,$9,
          csq[4],
          csq[18],
          csq[37],
          csq[38];
}' > annotated_somatic_vep.tsv

#Converted to xlsx and etracted DP>=15 variants

python3.7 << 'EOF'
import pandas as pd

tsv_path = "/path/annotated_somatic_vep.tsv"
out_path = "/path/annotated_somatic_vep_full.xlsx"

df = pd.read_csv(tsv_path, sep='\t', low_memory=False)
print(f"Total variants: {len(df)}")

df['DP'] = pd.to_numeric(df['DP'], errors='coerce')
df_dp15 = df[df['DP'] >= 15].reset_index(drop=True)
print(f"Variants with DP>=15: {len(df_dp15)}")

with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
    df.to_excel(writer, sheet_name="annotated_somatic_vep_full", index=False)
    df_dp15.to_excel(writer, sheet_name="DP15", index=False)

print(f"\nSaved: {out_path}")
EOF
