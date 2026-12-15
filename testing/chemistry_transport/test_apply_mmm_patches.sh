#!/usr/bin/env bash
# Self-test for src/core_atmosphere/physics/apply_mmm_patches.sh, over every
# MANIFEST entry (YSU, P3; MYNN, P4; new Tiedtke, C3): a pristine MMM-physics
# file is patched to the recorded result, a patched file is left
# alone, and a file with other edits is refused. The new Tiedtke patch is Laura
# Fowler's export plus a CheMPAS-A part, kept alone in
# cu_ntiedtke-export-plumes.chempas-part.diff: reversing that part leaves her
# file byte for byte. --revert (run by the physics
# Makefile before checkout_externals, which skips every external while one has
# local changes) restores the pinned file and a clean external; applying again
# restores the patched file with its earlier modification time, so an unchanged
# external does not trigger recompilation. Runs on copies in a temporary
# directory (the copy of physics_mmm is a git checkout of the pinned file); the
# build tree is not touched.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
physics=$repo/src/core_atmosphere/physics
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

failed=0
check() {
    if eval "$1"; then echo "PASS $2"; else echo "FAIL $2"; failed=1; fi
}

mkdir -p "$work/physics/physics_mmm"
cp "$physics/apply_mmm_patches.sh" "$work/physics/"
cp -r "$physics/patches" "$work/physics/"
mmm=$work/physics/physics_mmm
manifest=$work/physics/patches/mmm-physics/MANIFEST
# every target file in MANIFEST, from the pinned external
mapfile -t targets < <(awk '$1 !~ /^#/ && NF == 4 {sub("^physics_mmm/", "", $2); print $2}' "$manifest")
for t in "${targets[@]}"; do
    git -C "$physics/physics_mmm" show "HEAD:$t" > "$mmm/$t"
done
git -C "$mmm" init -q
git -C "$mmm" add "${targets[@]}"
git -C "$mmm" -c user.name=test -c user.email=test@example.invalid commit -q -m pinned
script=$work/physics/apply_mmm_patches.sh
hash() { sha256sum "$mmm/$1" | cut -d" " -f1; }
recorded() { awk -v t="physics_mmm/$1" -v c="$2" '$1 !~ /^#/ && $2 == t {print $c}' "$manifest"; }
all_hashes() {
    # all_hashes COLUMN: every target has the MANIFEST hash in COLUMN (3 pinned, 4 patched)
    local t
    for t in "${targets[@]}"; do [[ $(hash "$t") == $(recorded "$t" "$1") ]] || return 1; done
}
check '(( ${#targets[@]} == 4 ))' "MANIFEST lists the YSU, the two MYNN and the new Tiedtke targets"

check '"$script" > "$work/out1" 2>&1' "pristine files are patched"
check 'all_hashes 4' "patched files have the recorded hashes"
check 'grep -q xkzqx "$mmm/bl_ysu.F90"' "YSU export argument is present"
check 'grep -q "aw_up,ent_up" "$mmm/bl_mynn_subroutines.F90" && grep -q "aw_dn,ent_dn" "$mmm/bl_mynn_subroutines.F90" && grep -q edmf_aw_dn "$mmm/bl_mynn.F90"' \
      "MYNN plume export arguments are present"
check 'grep -q "pmfu_entr,pmfd_entr,pqu,plu,pqd,errmsg" "$mmm/cu_ntiedtke.F90"' \
      "new Tiedtke plume export arguments are present"
# Fowler's cu_ntiedtke.F90 (PACE-DAAQ/MMM-physics, gocart2G/cu_ntiedtke, 2da4b02)
fowler_sha256=7bc4e0239d749d8aa023c0978feaab80ae03016bcbcac8932e560ffb03365945
mkdir "$work/fowler"
cp "$mmm/cu_ntiedtke.F90" "$work/fowler/"
check 'patch --quiet --reverse "$work/fowler/cu_ntiedtke.F90" < "$work/physics/patches/mmm-physics/cu_ntiedtke-export-plumes.chempas-part.diff" && [[ $(sha256sum "$work/fowler/cu_ntiedtke.F90" | cut -d" " -f1) == "$fowler_sha256" ]]' \
      "patched cu_ntiedtke.F90 with the CheMPAS-A part reversed is Fowler's file"
check '"$script" > "$work/out2" 2>&1 && (( $(grep -c "already patched" "$work/out2") == 4 ))' \
      "second application is a no-op"

for t in "${targets[@]}"; do touch -d "2001-02-03 04:05:06" "$mmm/$t"; done
before=$(stat -c %Y "$mmm/bl_ysu.F90")
check '"$script" --revert > "$work/out4" 2>&1' "revert succeeds"
check 'all_hashes 3' "revert restores the pinned files"
check '[[ -z $(git -C "$mmm" status --porcelain) ]]' "revert leaves the external clean for checkout_externals"
check '"$script" --revert > "$work/out5" 2>&1 && (( $(grep -c "not patched" "$work/out5") == 4 )) && all_hashes 3' \
      "reverting the pinned files is a no-op"
check '"$script" > "$work/out6" 2>&1 && all_hashes 4' "applying after a revert patches again"
check 'for t in "${targets[@]}"; do [[ $(stat -c %Y "$mmm/$t") == "$before" ]] || exit 1; done' \
      "re-applied files keep their earlier modification times"
check '[[ -z $(git -C "$mmm" status --porcelain --ignored | grep -v "\.F90$") ]]' \
      "no state files are left in the external"

echo "! unrelated local edit" >> "$mmm/bl_mynn.F90"
check '! "$script" --revert > "$work/out7" 2>&1 && grep -q "unexpected contents" "$work/out7"' \
      "revert refuses a file with other edits"
check '! "$script" > "$work/out3" 2>&1 && grep -q "unexpected contents" "$work/out3"' \
      "a file with other edits is refused"

if (( failed )); then echo "test_apply_mmm_patches: FAIL"; exit 1; fi
echo "test_apply_mmm_patches: PASS"
