#Phasing 
 #LongPhase
 longphase phase \
  -s pass_somatic.vcf.gz \
  -b /path/sample.sorted.bam \
  -r /path/hg38.fa \
  -t 4 -o phased_prefix_control --ont
#WhatsHap
 whatshap phase \
  --output whatshap_control.vcf.gz \
  --reference /path/hg38.fa \
  pass_somatic.vcf.gz \
  /path/sample.sorted.bam \
  --ignore-read-groups
tabix -p vcf whatshap_control.vcf.gz

#Generating Haplotagged bam from WhatsHap
 whatshap haplotag \
  --output control_haplotagged.bam \
  --reference /path/hg38.fa \
  whatshap_control.vcf.gz \
  /path/sample.sorted.bam \
  --ignore-read-groups \
  --skip-missing-contigs
