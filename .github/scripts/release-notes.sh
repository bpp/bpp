#!/usr/bin/env bash
# Print the ChangeLog.md section for one version, to use as release notes.
#
# usage: release-notes.sh VERSION [CHANGELOG]
#
# The section starts at the heading "## [VERSION]" and ends before the next
# "## [" heading. Exits non-zero if the version has no section.

set -euo pipefail

version=$1
changelog=${2:-ChangeLog.md}

awk -v v="$version" '
  index($0, "## [" v "]") == 1 { found = 1; next }
  found && /^## \[/ { exit }
  found { print }
  END { if (!found) exit 1 }
' "$changelog"
