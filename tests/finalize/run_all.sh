#!/bin/bash
# Run the finalize_vcf.sh suite.  Usage: run_all.sh [case-name-substring]
#
# Optional, and unused at present: a case marked "# XFAIL:" in its header is expected to fail until
# the named change lands, and the runner reports XPASS once it starts passing -- the signal to delete
# the marker. Used while building #98 to make the target behaviour executable before implementing it;
# kept for the next change that wants the same.
#
# Without vt on PATH the cases run inside an image, which must be named explicitly:
#   RUFUS_SIF=/path/to/rufus_dev.sif bash run_all.sh
# A case that skips (local data absent) is counted as skip=, never as a pass.
# Resolve the image before the cd below, so a relative RUFUS_SIF means relative to where you ran this.
if command -v vt >/dev/null 2>&1; then
	echo "runner: native (vt on PATH)"
else
	[ -n "${RUFUS_SIF:-}" ] || { echo "ERROR: set RUFUS_SIF to the image under test, e.g. RUFUS_SIF=/path/to/rufus_dev.sif bash $0" >&2; exit 2; }
	[ -e "$RUFUS_SIF" ] || { echo "ERROR: RUFUS_SIF not found: $RUFUS_SIF" >&2; exit 2; }
	RUFUS_SIF="$(cd "$(dirname "$RUFUS_SIF")" && pwd)/$(basename "$RUFUS_SIF")"; export RUFUS_SIF
	echo "image: $RUFUS_SIF ($(date -r "$RUFUS_SIF" '+%F %R'))"
fi
cd "$(dirname "${BASH_SOURCE[0]}")"
filter="${1:-}"
pass=0 fail=0 skip=0 xfail=0 xpass=0
log="$(mktemp)"; trap 'rm -f "$log"' EXIT
for c in cases/t*.sh; do
	name="$(basename "$c" .sh)"
	[ -n "$filter" ] && [[ "$name" != *"$filter"* ]] && continue
	xfail_reason="$(grep -m1 '^# XFAIL:' "$c" | sed 's/^# XFAIL: *//')"
	echo "== $name${xfail_reason:+  [XFAIL: $xfail_reason]}"
	bash "$c" 2>&1 | tee "$log"
	if [ "${PIPESTATUS[0]}" -eq 0 ]; then
		if [ -n "$xfail_reason" ]; then echo "  XPASS -- remove the XFAIL marker"; xpass=$((xpass+1))
		elif grep -q 'SKIP:' "$log"; then skip=$((skip+1))
		else pass=$((pass+1)); fi
	else
		if [ -n "$xfail_reason" ]; then echo "  (expected failure)"; xfail=$((xfail+1))
		else fail=$((fail+1)); fi
	fi
done
echo
summary="pass=$pass fail=$fail"
[ "$skip" -gt 0 ] && summary="$summary skip=$skip"
[ "$xfail" -gt 0 ] && summary="$summary xfail=$xfail"
[ "$xpass" -gt 0 ] && summary="$summary xpass=$xpass"
echo "$summary"
[ "$fail" -eq 0 ]
