#!/bin/bash
# Turn the pileup annotations into FILTER codes. See CONTRACT.md ("Filter codes").
#
# The annotator records metrics; this step is where thresholds live, so the two never get confused and
# a run can be re-filtered without re-piling. It is reached only with --pileup-filter on.
#
#   PSB  strand bias:     FORMAT/SOR > 3 (SNV) or > 10 (indel)
#   PMQ  mapping quality: FORMAT/MQBZ < -12  (ALT-supporting reads map worse than REF reads)
#   PBQ  base quality:    FORMAT/BQBZ < -6   (ALT bases are lower quality than REF bases)
#
# ADD-ONLY. A code is appended to whatever FILTER the record already has; nothing else in the record is
# rewritten, a record that trips no code keeps its FILTER exactly as it was ("." stays "."), and no
# record is ever dropped. That is why this is plain awk rather than `bcftools filter`, which sets every
# passing record to PASS and reformats numbers on the way through.
#
# Missing never trips a code. SOR is "." below 10 ALT reads, the BZ statistics are "." without both REF
# and ALT reads, and composite (MNV) alleles are never judged at all -- the engine cannot count them
# (CONTRACT.md "Known limits"). So every call the pileup cannot see is left to the k-mer filters.
#
# Alt-only input (--kind altonly: a FASTQ/generator subject piled up on its mutant-read BAM) has no
# reference reads, so SOR there is only an ALT-vs-50/50 test and MQBZ/BQBZ cannot be formed. Those runs
# are passed through unchanged and rely on the contig-level strand filter instead.
set -euo pipefail

# Thresholds, each with the evidence that set it (COLO829 BLT50 ~176x vs BL, RUFUS raw pre-gate calls,
# SMaHT COLO829 truth set; none of the three removed a truth call genome-wide):
#   SOR  GATK hard-filter defaults. 94% agreement with interpret's contig SB on known false calls the
#        pileup can score; flags 31 of 36,649 truth SNVs, almost all single-caller chrY repeat sites.
#   MQBZ -12 removes 7 of 36,649 truth SNVs (0.02%) on the same CRAM.
#   BQBZ -6 is the sensitivity-first choice: 0 truth calls lost; -3 would catch ~1/3 of false calls
#        but cost 1.5% of truth calls.
SOR_SNV=3; SOR_INDEL=10; MQBZ_MIN=-12; BQBZ_MIN=-6

VCF=""; OUT=""; SAMPLE=""; KIND=""
while [ $# -gt 0 ]; do
	case "$1" in
		--vcf)    VCF="$2"; shift 2;;
		--out)    OUT="$2"; shift 2;;
		--sample) SAMPLE="$2"; shift 2;;
		--kind)   KIND="$2"; shift 2;;
		-h|--help) sed -n '2,23p' "$0" >&2; exit 2;;
		*) echo "filter_from_pileup.sh: unknown argument '$1'" >&2; exit 2;;
	esac
done
[ -n "$VCF" ] && [ -n "$OUT" ] || {
	echo "usage: filter_from_pileup.sh --vcf IN.vcf.gz --out OUT.vcf.gz [--sample NAME] [--kind bam|cram|altonly]" >&2; exit 2; }

if [ "$KIND" = altonly ]; then
	echo "filter_from_pileup: alt-only pileup (no reference reads); no pileup filter applied." >&2
	cp "$VCF" "$OUT"; bcftools index -f "$OUT"; exit 0
fi

# The pileup annotates the SUBJECT's sample column only; judge that column. Default: the first sample,
# which is where finalize_vcf.sh puts the subject.
[ -n "$SAMPLE" ] || SAMPLE="$(bcftools query -l "$VCF" | head -n 1)"

bcftools view --no-version "$VCF" | awk -F'\t' -v OFS='\t' -v sample="$SAMPLE" \
	-v sor_snv="$SOR_SNV" -v sor_indel="$SOR_INDEL" -v mqbz_min="$MQBZ_MIN" -v bqbz_min="$BQBZ_MIN" '
	function isnum(v) { return v ~ /^-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$/ }
	# Declare each code once. An input that already declares it (a re-filtered run) keeps its line.
	/^##FILTER=<ID=(PSB|PMQ|PBQ),/ { have[substr($0, 14, 3)] = 1 }
	/^##/ { print; next }
	/^#CHROM/ {
		if (!have["PSB"]) print "##FILTER=<ID=PSB,Description=\"Pileup strand bias: FORMAT/SOR > " sor_snv " (SNV) or > " sor_indel " (indel). Judged only with >= 10 ALT reads; never for composite alleles\">"
		if (!have["PMQ"]) print "##FILTER=<ID=PMQ,Description=\"Pileup mapping quality: ALT-supporting reads map worse than REF reads, FORMAT/MQBZ < " mqbz_min "\">"
		if (!have["PBQ"]) print "##FILTER=<ID=PBQ,Description=\"Pileup base quality: ALT bases are lower quality than REF bases, FORMAT/BQBZ < " bqbz_min "\">"
		for (i = 10; i <= NF; i++) if ($i == sample) col = i
		if (!col) { print "filter_from_pileup: sample \"" sample "\" not in the VCF" > "/dev/stderr"; exit 3 }
		print; next
	}
	{
		# Composite allele (REF/ALT same length, > 1 bp): the engine cannot score it, so never judge it.
		if (length($4) == length($5) && length($4) > 1) { print; next }
		snv = (length($4) == 1 && length($5) == 1)
		nk = split($9, keys, ":"); split($col, vals, ":")
		sor = mqbz = bqbz = "."
		for (i = 1; i <= nk; i++) {
			if (keys[i] == "SOR") sor = vals[i]; else if (keys[i] == "MQBZ") mqbz = vals[i]; else if (keys[i] == "BQBZ") bqbz = vals[i]
		}
		# interpret writes codes with a trailing ";" (e.g. "SB;"); do not turn that into "SB;;PSB".
		f = $7; sub(/;+$/, "", f); if (f == "." || f == "PASS") f = ""
		split(f, cur, ";"); delete has; for (i in cur) has[cur[i]] = 1
		codes = ""
		if (isnum(sor) && sor + 0 > (snv ? sor_snv : sor_indel) && !has["PSB"]) codes = codes ";PSB"
		if (isnum(mqbz) && mqbz + 0 < mqbz_min && !has["PMQ"]) codes = codes ";PMQ"
		if (isnum(bqbz) && bqbz + 0 < bqbz_min && !has["PBQ"]) codes = codes ";PBQ"
		# A code already present (a re-filtered file) is not added twice.
		if (codes != "") $7 = (f == "") ? substr(codes, 2) : f codes
		print
	}' | bgzip > "$OUT"
bcftools index -f "$OUT"

echo "filter_from_pileup: $(bcftools view -H "$OUT" | awk -F'\t' '$7 ~ /(^|;)(PSB|PMQ|PBQ)(;|$)/' | wc -l) record(s) given a pileup filter code" >&2
