#!/bin/bash
# The pileup filter step (phase 2): each code fires exactly where its threshold says, never on a missing
# value or a composite allele, and the step changes nothing in a record except appending to FILTER.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
FIX="$HERE/fixture"
FILTER="$ROOT/post_process/pileup/filter_from_pileup.sh"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
rc=0

# One record per case. The second sample carries values that WOULD trip every code, so a filter that
# read the wrong column would show up as codes on records that should have none.
{ printf '##fileformat=VCFv4.2\n##contig=<ID=chr20,length=64444167>\n'
  printf '##FILTER=<ID=PA,Description="PoorAlignment">\n##FILTER=<ID=SB,Description="Contig strand bias">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  for t in SOR MQBZ BQBZ; do printf '##FORMAT=<ID=%s,Number=1,Type=Float,Description="%s">\n' $t $t; done
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSUBJ\tOTHER\n'
  r() { printf 'chr20\t%s\tcase_%s\t%s\t%s\t.\t%s\t.\tGT:SOR:MQBZ:BQBZ\t0/1:%s\t0/1:99:-99:-99\n' "$@"; }
  r 1000 snv_sor_above    A C   .   4.000:0:0          # SOR > 3 on an SNV        -> PSB
  r 2000 snv_sor_at       A C   .   3.000:0:0          # exactly 3 is not above   -> none
  r 3000 indel_sor_5      AC A  .   5.000:0:0          # indel cutoff is 10       -> none
  r 4000 indel_sor_11     A AT  .   11.000:0:0         #                          -> PSB
  r 5000 mnv_all_bad      AC GT .   20.000:-50:-50     # composite: never judged  -> none
  r 6000 sor_missing      A C   .   .:.:.              # missing never trips      -> none
  r 7000 mqbz_below       A C   .   1.000:-12.5:0      #                          -> PMQ
  r 8000 mqbz_at          A C   .   1.000:-12:0        # exactly -12 is not below -> none
  r 9000 bqbz_below       A C   .   1.000:0:-6.1       #                          -> PBQ
  r 10000 bqbz_at         A C   .   1.000:0:-6         #                          -> none
  r 11000 all_three       A C   .   9.000:-20:-20      #                          -> PSB;PMQ;PBQ
  r 12000 keeps_existing  A C   PA  4.000:0:0          # existing code kept       -> PA;PSB
  r 13000 trailing_semi   A C   'SB;' 4.000:0:0        # interpret style "SB;"    -> SB;PSB
  r 14000 pass_replaced   A C   PASS 4.000:0:0         # PASS no longer true      -> PSB
} | bgzip > "$TMP/in.vcf.gz"
bcftools index -f "$TMP/in.vcf.gz"

bash "$FILTER" --vcf "$TMP/in.vcf.gz" --out "$TMP/out.vcf.gz" --sample SUBJ 2>"$TMP/err" \
	|| { echo "  FAIL: filter exited non-zero"; sed 's/^/    /' "$TMP/err"; exit 1; }

# 1. Every case gets exactly the expected FILTER.
want="case_snv_sor_above PSB
case_snv_sor_at .
case_indel_sor_5 .
case_indel_sor_11 PSB
case_mnv_all_bad .
case_sor_missing .
case_mqbz_below PMQ
case_mqbz_at .
case_bqbz_below PBQ
case_bqbz_at .
case_all_three PSB;PMQ;PBQ
case_keeps_existing PA;PSB
case_trailing_semi SB;PSB
case_pass_replaced PSB"
got="$(bcftools query -f '%ID %FILTER\n' "$TMP/out.vcf.gz" 2>/dev/null)"
if [ "$got" = "$want" ]; then
	echo "  ok: each code fires exactly at its threshold (14 cases, incl. MNV, missing, boundaries)"
else
	echo "  FAIL: FILTER mismatch"; diff <(echo "$want") <(echo "$got") | sed 's/^/    /'; rc=1
fi

# 2. Add-only: apart from FILTER and the three new header lines, the output is byte-identical.
strip() { bcftools view --no-version "$1" 2>/dev/null | grep -v '^##FILTER=<ID=P[SMB][BQ],' | cut -f1-6,8-; }
if diff <(strip "$TMP/in.vcf.gz") <(strip "$TMP/out.vcf.gz") >/dev/null; then
	echo "  ok: nothing but FILTER changes (values are not reformatted, no record is dropped)"
else
	echo "  FAIL: the filter altered something other than FILTER"; rc=1
fi

# 3. Each code declared exactly once.
for c in PSB PMQ PBQ; do
	n=$(bcftools view -h "$TMP/out.vcf.gz" 2>/dev/null | grep -c "^##FILTER=<ID=$c,")
	[ "$n" -eq 1 ] || { echo "  FAIL: $c declared $n times"; rc=1; }
done
[ $rc -eq 0 ] && echo "  ok: PSB, PMQ and PBQ each declared once in the header"

# 4. Re-filtering an already filtered file must not duplicate header lines or codes.
bash "$FILTER" --vcf "$TMP/out.vcf.gz" --out "$TMP/out2.vcf.gz" --sample SUBJ 2>/dev/null
n=$(bcftools view -h "$TMP/out2.vcf.gz" 2>/dev/null | grep -c '^##FILTER=<ID=PSB,')
f=$(bcftools query -i 'ID="case_all_three"' -f '%FILTER' "$TMP/out2.vcf.gz" 2>/dev/null)
if [ "$n" -eq 1 ] && [ "$f" = "PSB;PMQ;PBQ" ]; then echo "  ok: re-filtering is idempotent"
else echo "  FAIL: re-filtering gave $n PSB header line(s), FILTER '$f'"; rc=1; fi

# 5. Alt-only input has no reference reads, so nothing is judged and the file passes through.
bash "$FILTER" --vcf "$TMP/in.vcf.gz" --out "$TMP/alt.vcf.gz" --sample SUBJ --kind altonly 2>/dev/null
if diff <(bcftools view --no-version "$TMP/in.vcf.gz") <(bcftools view --no-version "$TMP/alt.vcf.gz") >/dev/null; then
	echo "  ok: --kind altonly passes the VCF through unchanged"
else echo "  FAIL: altonly input was filtered"; rc=1; fi

# 6. Default sample is the first column (where finalize_vcf.sh puts the subject).
bash "$FILTER" --vcf "$TMP/in.vcf.gz" --out "$TMP/def.vcf.gz" 2>/dev/null
if [ "$(bcftools query -f '%FILTER\n' "$TMP/def.vcf.gz")" = "$(bcftools query -f '%FILTER\n' "$TMP/out.vcf.gz")" ]; then
	echo "  ok: without --sample, the first sample column is judged"
else echo "  FAIL: default sample is not the first column"; rc=1; fi

# 7. End to end on the real fixture: annotate the golden pileup table, then filter. No fixture site is
#    strand-biased (max SOR 2.06) and the BZ statistics are all mild, so nothing may be flagged.
bcftools view "$FIX/sites.vcf" -Ov 2>/dev/null | awk -F'\t' -v OFS='\t' '
	/^##fileformat/{print; print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"; next}
	/^##/{print; next} /^#CHROM/{print $0,"FORMAT","tumor"; next} {print $0,"GT","0/1"}' | bgzip > "$TMP/fx.vcf.gz"
bcftools index -f "$TMP/fx.vcf.gz"
bash "$ROOT/post_process/pileup/annotate_from_pileup.sh" --vcf "$TMP/fx.vcf.gz" --out "$TMP/fx.ann.vcf.gz" \
	--table "$FIX/golden.subject.tsv" 2>/dev/null
bash "$FILTER" --vcf "$TMP/fx.ann.vcf.gz" --out "$TMP/fx.flt.vcf.gz" 2>/dev/null
n=$(bcftools view -H "$TMP/fx.flt.vcf.gz" 2>/dev/null | awk -F'\t' '$7 ~ /P(SB|MQ|BQ)/' | wc -l)
if [ "$n" -eq 0 ] && [ "$(bcftools view -H "$TMP/fx.flt.vcf.gz" | wc -l)" -eq 9 ]; then
	echo "  ok: annotate -> filter on the fixture flags none of its 9 unbiased sites"
else echo "  FAIL: $n fixture site(s) flagged"; rc=1; fi

exit $rc
