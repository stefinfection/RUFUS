#!/bin/bash
# --pileup-filter is plumbed through finalize_vcf.sh, and turning it on changes nothing but FILTER.
#
# Which records get which code is tests/pileup/test_filter.sh's job; the fixture BAM has no strand-biased
# site, so here every record should come out the same either way. What this case guards is the wiring:
# `on` must actually reach filter_from_pileup.sh after annotation, `off` must not, and the two outputs
# must agree record for record.
set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../lib.sh"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
GEN=t.generator
BAM="$FIXTURES/somatic/tumor.bam"
[ -e "$BAM" ] || { echo "  SKIP: missing $BAM"; exit 0; }

for mode in off on; do
	root="$TMP/$mode"; mkdir -p "$root/rufus_chr20/Intermediates"
	bash "$TESTS_DIR/make_input.sh" "$root/rufus_chr20/$GEN.V2.overlap.hashcount.fastq.bam.vcf" 2>/dev/null
	run_finalize "$root" --controls "" --subject-align "$BAM" --pileup-filter "$mode" >"$root/log" 2>&1
	code=$?
	[ "$code" = 77 ] && { echo "  SKIP: no runner"; exit 0; }
	[ -s "$root/temp.RUFUS.Final.t.bam.chr20.vcf.gz" ] || {
		echo "  FAIL: no final VCF with --pileup-filter $mode (exit $code)"; tail -5 "$root/log" | sed 's/^/    /'; exit 1; }
done
OFF="$TMP/off/temp.RUFUS.Final.t.bam.chr20.vcf.gz"; ON="$TMP/on/temp.RUFUS.Final.t.bam.chr20.vcf.gz"
rc=0

# The pileup must have run in both, or this case proves nothing about the filter.
for f in "$OFF" "$ON"; do
	bcftools view -h "$f" 2>/dev/null | grep -q '^##FORMAT=<ID=SOR,' || { echo "  FAIL: $f has no pileup annotation"; rc=1; }
done

if grep -q 'filter_from_pileup:' "$TMP/on/log" && ! grep -q 'filter_from_pileup:' "$TMP/off/log"; then
	ok "the filter step runs with 'on' and not with 'off'"
else fail "filter step ran in the wrong mode"; rc=1; fi

n_on=$(bcftools view -h "$ON" 2>/dev/null | grep -c '^##FILTER=<ID=P[SMB][BQ],')
n_off=$(bcftools view -h "$OFF" 2>/dev/null | grep -c '^##FILTER=<ID=P[SMB][BQ],')
if [ "$n_on" -eq 3 ] && [ "$n_off" -eq 0 ]; then ok "PSB/PMQ/PBQ declared only when the filter is on"
else fail "filter codes declared $n_on time(s) with 'on', $n_off with 'off'"; rc=1; fi

if diff <(bcftools view -H "$OFF" 2>/dev/null) <(bcftools view -H "$ON" 2>/dev/null) >/dev/null; then
	ok "records identical with the filter on and off ($(bcftools view -H "$ON" | wc -l) records, none biased)"
else fail "turning the filter on changed records on an unbiased fixture"; rc=1; fi

exit $rc
