#!/usr/bin/env bash
# Run every control file under examples/ with a very short chain, to check
# that the shipped examples are accepted by the binary being released.
#
# usage: test-examples.sh BPP_BINARY [EXAMPLES_DIR]
#
# Each control file is copied with burnin, sampfreq and nsample reduced and
# run in a scratch copy of its example folder. The script fails if any
# example exits with a non-zero status.

set -u

bpp=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
examples=${2:-examples}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

cp -R "$examples" "$work/examples"

failed=0
count=0
while IFS= read -r ctl; do
  count=$((count + 1))
  dir=$(dirname "$ctl")
  name=$(basename "$ctl" .ctl)
  short="$dir/ci_$name.ctl"
  sed -E \
    -e 's/^([[:space:]]*)burnin[[:space:]]*=.*/\1burnin = 0/I' \
    -e 's/^([[:space:]]*)sampfreq[[:space:]]*=.*/\1sampfreq = 1/I' \
    -e 's/^([[:space:]]*)nsample[[:space:]]*=.*/\1nsample = 3/I' \
    -e "s/^([[:space:]]*)jobname[[:space:]]*=.*/\1jobname = ci_$name/I" \
    "$ctl" > "$short"
  rel=${ctl#"$work/"}
  if (cd "$dir" && "$bpp" --cfile "$(basename "$short")" > "ci_$name.log" 2>&1); then
    echo "PASS  $rel"
  else
    echo "FAIL  $rel"
    tail -n 20 "$dir/ci_$name.log" | sed 's/^/      /'
    failed=$((failed + 1))
  fi
done < <(find "$work/examples" -name '*.ctl' ! -name 'ci_*' | sort)

echo "$count example control files, $failed failed"
[ "$count" -gt 0 ] && [ "$failed" -eq 0 ]
