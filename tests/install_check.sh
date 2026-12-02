#!/usr/bin/env bash
# Checks an installation of mmcif-tools (0.2.1 or later) on a machine: the three manual tests of PLAN.md §17,
# with their results checked. Run it with the environment of that installation active:
#
#     bash install_check.sh            # uses python3
#     bash install_check.sh python     # or another Python
#
# Test 1 needs nothing else; tests 2 and 3 download 4HHB from the RCSB and tools/smoke_test.py from GitHub (they
# are skipped without network). It works in a temporary folder, removed at the end. Exit status 1 if a check fails.

set -u
PY=${1:-python3}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work" || exit 1
passed=0 failed=0 skipped=0

check() {  # name, expected text, actual text
    if grep -qF -- "$2" <<<"$3"; then
        echo "ok      $1"
        passed=$((passed + 1))
    else
        echo "FAIL    $1: expected '$2', got:"
        sed 's/^/          /' <<<"$3" | head -8
        failed=$((failed + 1))
    fi
}

download() {  # url, file (with Python, so that curl or wget are not needed)
    "$PY" -c "import sys, urllib.request; urllib.request.urlretrieve(sys.argv[1], sys.argv[2])" "$1" "$2" 2>/dev/null
}

echo "== Which installation"
if ! "$PY" -c "import mmciftools" 2>/dev/null; then
    echo "FAIL    mmcif-tools is not installed for $("$PY" -c 'import sys; print(sys.executable)' 2>/dev/null || echo "$PY")"
    exit 1
fi
"$PY" -c "import sys, mmciftools; print('mmcif-tools', mmciftools.__version__, 'for', sys.executable)"
scripts=$("$PY" -c "import sysconfig; print(sysconfig.get_path('scripts'))")
found=$(command -v mmcif_wc || true)
echo "mmcif_wc: ${found:-not on the PATH}"
check "the commands on the PATH are this Python's" "$scripts" "$(dirname "${found:-none}")"
check "version 0.2.1 or later" "True" "$("$PY" -c "import mmciftools; print(tuple(map(int, mmciftools.__version__.split('.')[:3])) >= (0, 2, 1))")"

echo "== Test 1: a small file written here (no network)"
cat > tiny.cif <<'EOF'
data_tiny
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 1
C 2
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 1 GLY A N  1
ATOM   2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 1 GLY A CA 1
ATOM   3 N N  . GLY B 1 1 ? 5.000 0.000 0.000 1.00 10.00 1 GLY B N  1
HETATM 4 O O  . HOH C 2 . ? 9.000 0.000 0.000 1.00 20.00 2 HOH A O  1
#
EOF
check "mmcif_validate" "No errors" "$(mmcif_validate tiny.cif 2>&1)"  # warnings: no _entity, ... (0.2.2)
mmcif_selchain -A tiny.cif | mmcif_delhetatm | mmcif_tidy > out.cif
check "selchain | delhetatm | tidy: _struct_asym keeps chain A only" "$(printf '_struct_asym.entity_id\nA 1\n#')" \
    "$(grep -A2 '_struct_asym.entity_id' out.cif)"
check "mmcif_wc: 1 chain, 2 atoms" "$(printf 'No. chains:\t1')" "$(mmcif_wc -ca out.cif)"
check "mmcif_wc: atoms CA,N" "CA,N" "$(mmcif_wc -a out.cif)"
check "mmcif_topdb" "ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C" "$(mmcif_topdb out.cif)"

echo "== Test 2: 4HHB from the RCSB"
if mmcif_fetch 4hhb > 4hhb.cif 2>/dev/null && [ -s 4hhb.cif ]; then
    check "mmcif_info" "Resolution:	1.74 A" "$(mmcif_info 4hhb.cif)"
    check "mmcif_wc: the whole entry" "$(printf 'No. atoms:\t4384')" "$(mmcif_wc 4hhb.cif)"
    mmcif_selchain -A 4hhb.cif | mmcif_delhetatm > 4hhb_A.cif
    check "selchain -A | delhetatm: 141 residues" "$(printf 'No. residues:\t141')" "$(mmcif_wc 4hhb_A.cif)"
    check "selchain -A | delhetatm: 1069 atoms, no HETATM" "$(printf 'No. atoms:\t1069\t(1069.0/model)\nNo. HETATM:\t0')" \
        "$(mmcif_wc 4hhb_A.cif)"
    check "the assembly follows (0.2.1)" "$(printf 'Assembly:\t1\t1 chain\tmonomeric')" "$(mmcif_info 4hhb_A.cif)"
    check "mmcif_validate on the output" "No errors, 0 warning(s)" "$(mmcif_validate 4hhb_A.cif 2>&1)"
    check "mmcif_tofasta" "VLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGK" "$(mmcif_tofasta 4hhb_A.cif)"
    gzip -c 4hhb.cif > 4hhb.cif.gz
    check "a gzipped input" "A,B,C,D" "$(mmcif_wc -c 4hhb.cif.gz)"
else
    echo "skipped (no network, or the RCSB did not answer)"
    skipped=$((skipped + 1))
fi

echo "== Test 3: tools/smoke_test.py (every command, and 9 pipelines)"
if download https://raw.githubusercontent.com/matteo-cagiada/mmcif-tools/main/tools/smoke_test.py smoke_test.py; then
    out=$("$PY" smoke_test.py 2>&1)
    sed 's/^/          /' <<<"$out" | head -1
    check "every command answers --help" "53 commands answer --help" "$out"
    check "the pipelines" "0 failure(s)" "$out"
else
    echo "skipped (no network, or GitHub did not answer)"
    skipped=$((skipped + 1))
fi

echo "== $passed passed, $failed failed, $skipped test(s) skipped"
[ "$failed" -eq 0 ]
