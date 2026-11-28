#Haplotypecaller

# Germline calling
gatk HaplotypeCaller \
  -R /path/hg38.fa \
  -I /path/sample.sorted.bam \
  -O /path/sample_germline.vcf.gz

bcftools norm -m -any /path/sample_germline.vcf.gz 
-Oz -o /path/sample_germline.norm.vcf.gz

# VEP annotation
vep \
  -i /path/sample_germline.norm.vcf.gz \
  -o sample_germline.VEP.hg38.vcf \
  --vcf \
  --compress_output bgzip \
  --dir_cache /path/ensembl-vep \
  --offline \
  --check_existing \
  --assembly GRCh38 \
  --symbol \
  --everything \
  --fork 4

# Extract + DP>=15 
bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t[%DP]\t[%AD]\t[%AF]\t%INFO/CSQ\n' \
  sample_germline.VEP.hg38.vcf | \
awk -F'\t' '
BEGIN{
OFS="\t";
print "CHROM","START","END","REF","ALT","CONSEQUENCE","DP","AD","AF","RSID","SYMBOL","SIFT","POLYPHEN"
}
{
dp=$5
if (dp < 15) next

start=$2
ref=$3
alt=$4
ad=$6
af=$7
csq=$8

end=start + length(ref) - 1

split(csq, transcripts, ",")
split(transcripts[1], fields, "|")

consequence=fields[2]
rsid=fields[18]
symbol=fields[4]
sift=fields[37]
polyphen=fields[38]

print $1, start, end, ref, alt, consequence, dp, ad, af, rsid, symbol, sift, polyphen
}
' > sample_germline_DP15_VEP.tsv
