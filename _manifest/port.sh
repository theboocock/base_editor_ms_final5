#!/usr/bin/env bash
# Port one ms_final4 analysis script into ms_final5.
#
# The rewrites are mechanical and deliberately few. Anything this cannot do is left
# alone and reported, so a script that needs judgement fails loudly here rather than
# silently producing different numbers.
#
#   usage:  _manifest/port.sh analysis/05_variant_classes/07_activity_burden_decomposition.R
#
# WHY copy(cbe_df) AND NOT cbe_df. In ms_final4 every script did its own
# qs_read("data/cache/cbe_df.qs"), so each got a PRIVATE table and `:=` on it was
# harmless. load_frozen.R hands out ONE shared table, so an unguarded `:=` would mutate
# it for every later script in the same session. Substituting copy() preserves the old
# semantics exactly. A filtered read -- cbe_df[cond] -- already returns a new table and
# is left as-is.
#
# copy() IS NAMESPACED. Several scripts read the session table before they attach
# data.table -- 02_effect_size_distribution_test.R does it on its second line -- so a
# bare copy() fails with "could not find function". data.table::copy() always works.

set -euo pipefail
SRC_ROOT="/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan/ms_final4"
DST_ROOT="$(cd "$(dirname "$0")/.." && pwd)"

rel="$1"
src="$SRC_ROOT/$rel"
dst="$DST_ROOT/$rel"
[ -f "$src" ] || { echo "no such script: $src" >&2; exit 1; }
mkdir -p "$(dirname "$dst")"

perl -0pe '
  # the session: load_frozen replaces load_data.R and the output_paths scaffold
  s{^source\("ms_final4/_scaffolds/output_paths\.R"\)\n}{source("load_frozen.R")\n}mg;
  s{^source\("analysis/00_setup/load_data\.R"\)\n}{source("load_frozen.R")\n}mg;
  # a script that sourced BOTH load_data.R and output_paths.R now has two identical
  # source lines; sourcing twice is harmless but it reads like an accident, so collapse.
  s{(^source\("load_frozen\.R"\)\n)+}{$1}mg;
  # remaining scaffolds live in this tree now
  s{"ms_final4/_scaffolds/}{"_scaffolds/}g;
  # cross-script reads of results written by another script. The ms_final4 prefix
  # goes: the dependency closure guarantees the producer is in this tree, writing to
  # ITS results/. plots/ is deliberately NOT rewritten -- analysis/ does not draw
  # here, so a plots/ path must surface as UNRESOLVED and be dealt with by hand.
  # (No apostrophes in here: the perl program is in a single-quoted shell string.)
  s{"ms_final4/results/}{"results/}g;
  s{"ms_final4", "results"}{"results"}g;
  # header comments naming the old tree, so a ported file documents where it now writes
  s{ms_final4/(results|analysis|figures)/}{$1/}g;
  # the frozen tables, read whole -> the shared object, copied (see header)
  s{as\.data\.table\(qs2::qs_read\("data/cache/cbe_df\.qs"\)\)}{data.table::copy(cbe_df)}g;
  s{qs2::qs_read\("data/cache/cbe_df\.qs"\)}{data.table::copy(cbe_df)}g;
  s{as\.data\.table\(qs2::qs_read\("data/cache/cbe_full_export\.qs"\)\$df\)}{data.table::copy(guide_universe)}g;
  # randomer_guide_df and cbe_gene_stat were dropped from load_frozen.R (no readers), so
  # they are NOT mapped here: a ported script naming one should fail loudly on the
  # untranslated path rather than quietly bind a table the tree no longer carries.
  s{as\.data\.table\(qs2::qs_read\("data/cache/(rguide_df|guide_depletion|cbe_gene_stat_joint)\.qs"\)\)}{data.table::copy($1)}g;
' "$src" > "$dst"

# load_frozen must be sourced exactly once, and BEFORE the first use of a frozen table.
#
# Position matters, and the rewrites above do not guarantee it. A script that read
# cbe_df.qs on one line and sourced output_paths.R two lines later ends up with
# data.table::copy(cbe_df) ABOVE the source() that defines cbe_df -- the table is used
# before it exists. So rather than patch in place: drop every source("load_frozen.R")
# the rewrites produced, then put exactly one at the top of the executable body, ahead
# of the library block. That is safe because load_frozen calls everything through ::
# and binds promises, so sourcing it attaches nothing and reads nothing.
perl -0pi -e 's{^source\("load_frozen\.R"\)\n}{}mg' "$dst"
perl -0pi -e 's{^(?!\s*#)(?=\s*\S)}{source("load_frozen.R")\n}m' "$dst"

echo "ported: $rel"
# devtools::load_all() has no package to load in this tree. Of the four kept scripts
# that call it, two need nothing from it (vestigial -- delete the call) and two need
# exactly one function each: 06_guide_array_table.R wants load_array_manifest, which
# freeze/01 supersedes with the `manifest` table, and 02h_simpson_vs_entropy.R wants
# load_yeast_alignment_features. Flag it; do not guess which case this is.
if grep -q 'load_all' "$dst"; then
  echo "  ** devtools::load_all present -- no package in this tree. Decide: vestigial, or vendor what it uses."
  grep -n 'load_all' "$dst" | sed 's/^/      /'
fi
left=$(grep -nE '"(data/|\.\./|/media/|/home/|ms_final[0-9])' "$dst" || true)
if [ -n "$left" ]; then
  echo "  ** UNRESOLVED paths still escaping:"
  echo "$left" | sed 's/^/      /'
fi
