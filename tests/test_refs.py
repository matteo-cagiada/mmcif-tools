"""
Tests of the metadata kept in step with the edits (mmciftools/_refs.py, PLAN.md §15): the tables that name
chains, residues or atoms follow every tool.

Skipped unless the real entries have been fetched with `python tests/fetch_real.py`.
"""

import io
import os
import unittest

from support import (  # noqa: E402
    edit_rows, read, read_path, real_entries, roundtrip, rows, run_tool, split_by_filtering, split_files)
from test_real import INF, calls_for  # noqa: E402

from mmciftools import (  # noqa: E402
    _atoms, _cif, _refs, mmcif_chain, mmcif_delchain, mmcif_delhetatm, mmcif_delmeta, mmcif_delres, mmcif_delresname,
    mmcif_keepcat, mmcif_label2auth, mmcif_reres, mmcif_rplresname, mmcif_selaltloc, mmcif_selatom, mmcif_selchain, mmcif_selhetatm,
    mmcif_selmodel, mmcif_shiftres, mmcif_uniqname, mmcif_validate)

REAL = {os.path.basename(p).split('.')[0]: p for p in real_entries()}
SMALL = [p for p in REAL.values() if os.path.getsize(p) < 1000000]  # the ribosomes take minutes
SKIP = 'real entries not fetched (run: python tests/fetch_real.py)'
# Tools that give chains names other chains had: a row may then name an old residue by chance.
REUSE_NAMES = ('mmcif_label2auth', 'mmcif_label2auth -chain')


def source(text):
    return _atoms.as_source(io.StringIO(text, newline=''))


def table(text, category, *columns):
    return [tuple(r.get(c) for c in columns) for r in rows(text, category)]


def entry(name):
    return read_path(REAL[name])


@unittest.skipUnless(REAL, SKIP)
class TestEveryTool(unittest.TestCase):

    def test_no_row_out_of_step(self):
        """Every tool of test_real on the entries: no row names something without atoms that had atoms
        before, or gives author ids other than its atoms'."""
        for path in SMALL:
            text = read_path(path)
            before = _refs.look(source(text))
            self.assertEqual(_refs.problems(source(text)), [], path)
            for label, module, args in calls_for([r.as_dict() for r in rows(text)]):
                try:
                    out = run_tool(module, text, *args)
                except _cif.CIFError:
                    continue  # a refusal (tested in test_real)
                found = [m for c, k, m in _refs.problems(source(out), before)
                         if not (k == 'removed' and label in REUSE_NAMES)]
                self.assertEqual(found[:3], [], (path, label))

    def test_split_files_are_selections(self):
        for name in ('4hhb', '1kx5'):
            text = entry(name)
            self.assertEqual(split_files(text, None), split_by_filtering(text, None), name)


@unittest.skipUnless(REAL, SKIP)
class TestRenames(unittest.TestCase):

    def test_renumbering(self):
        out = run_tool(mmcif_reres, entry('4hhb'), 101)
        self.assertEqual(table(out, '_struct_conf', 'id', 'beg_auth_seq_id', 'end_auth_seq_id')[0], ('HELX_P1', '103', '118'))
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'seq_id', 'pdb_seq_num', 'auth_seq_num')[0], ('1', '101', '101'))

    def test_unobserved_residues_get_unknown_numbers(self):
        """1STP: residues 1-12 have no atoms; after mmcif_reres their old numbers would be other residues'."""
        out = run_tool(mmcif_reres, entry('1stp'), 1)
        self.assertEqual(table(out, '_pdbx_unobs_or_zero_occ_residues', 'label_seq_id', 'auth_seq_id')[0], ('1', '?'))
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'seq_id', 'pdb_seq_num')[:1] +
                         table(out, '_pdbx_poly_seq_scheme', 'seq_id', 'pdb_seq_num')[12:13], [('1', '?'), ('13', '1')])

    def test_shifting_moves_unobserved_residues_too(self):
        out = run_tool(mmcif_shiftres, entry('1stp'), 100)
        self.assertEqual(table(out, '_pdbx_unobs_or_zero_occ_residues', 'auth_seq_id')[0], ('101',))
        self.assertEqual(table(out, '_struct_ref_seq', 'pdbx_auth_seq_align_beg', 'pdbx_auth_seq_align_end'),
                         [('101', '259')])

    def test_label_ids_onto_unobserved_residues(self):
        """1KX5: the alignments start at residues without atoms; their chains follow from the label ids."""
        out = run_tool(mmcif_label2auth, entry('1kx5'), True, True)
        polymers = {a['auth_asym_id'] for a in rows(out) if a['label_seq_id'] != '.'}
        self.assertEqual({s for (v,) in table(out, '_entity_poly', 'pdbx_strand_id') for s in v.split(',')}, polymers)
        self.assertLessEqual({s for (s,) in table(out, '_struct_ref_seq', 'pdbx_strand_id')}, polymers)
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'asym_id', 'pdb_strand_id', 'seq_id', 'pdb_seq_num'),
                         table(out, '_pdbx_poly_seq_scheme', 'asym_id', 'asym_id', 'seq_id', 'seq_id'))

    def test_residue_names(self):
        out = run_tool(mmcif_rplresname, entry('4hhb'), ('HEM', 'HEB'))
        self.assertEqual({c for (c,) in table(out, '_struct_site', 'pdbx_auth_comp_id')}, {'PO4', 'HEB'})
        self.assertIn(('HEB',), table(out, '_pdbx_entity_nonpoly', 'comp_id'))
        ids = [c for (c,) in table(out, '_chem_comp', 'id')]
        self.assertIn('HEB', ids)  # the atoms keep their definition, under the new name
        self.assertNotIn('HEM', ids)

    def test_residue_names_already_defined(self):
        """Renamed to a name that has a definition: that one stays, the old name's goes."""
        text = entry('4hhb')
        out = run_tool(mmcif_rplresname, text, ('PO4', 'HOH'))
        before = table(text, '_chem_comp', 'id', 'name')
        self.assertEqual(table(out, '_chem_comp', 'id', 'name'), [r for r in before if r[0] != 'PO4'])


@unittest.skipUnless(REAL, SKIP)
class TestRemovals(unittest.TestCase):

    def test_one_chain(self):
        text = entry('4hhb')
        out = run_tool(mmcif_selchain, text, ['A'])
        labels = list(dict.fromkeys(a['label_asym_id'] for a in rows(out)))
        self.assertEqual(table(out, '_struct_asym', 'id'), [(c,) for c in labels])
        self.assertEqual(table(out, '_pdbx_struct_assembly_gen', 'asym_id_list'), [(','.join(labels),)])
        self.assertEqual(table(out, '_pdbx_struct_assembly', 'oligomeric_count', 'oligomeric_details'),
                         [('1', 'monomeric')])
        self.assertEqual(table(out, '_entity_poly', 'entity_id', 'pdbx_strand_id'), [('1', 'A')])
        self.assertEqual(table(out, '_entity', 'id', 'pdbx_number_of_molecules')[0], ('1', '1'))
        self.assertEqual({a for (a,) in table(out, '_pdbx_poly_seq_scheme', 'asym_id')}, {'A'})
        self.assertEqual({s for (s,) in table(out, '_struct_site_gen', 'site_id')}, {'AC3'})  # the heme of A
        self.assertEqual(table(out, '_struct_site', 'id'), [('AC3',)])

    def test_ranges_are_trimmed(self):
        out = run_tool(mmcif_delres, entry('4hhb'), (3, 5, 1))
        helix = [r for r in rows(out, '_struct_conf') if r['id'] == 'HELX_P1'][0]
        self.assertEqual((helix['beg_label_seq_id'], helix['beg_auth_seq_id'], helix['end_auth_seq_id']), ('6', '6', '18'))
        gone = run_tool(mmcif_delres, entry('4hhb'), (50, 51, 1))
        self.assertNotIn('HELX_P4', [r['id'] for r in rows(gone, '_struct_conf')])

    def test_sheets(self):
        out = run_tool(mmcif_delres, entry('1stp'), (28, 33, 1))  # strand 2 of sheet A
        self.assertEqual(table(out, '_struct_sheet', 'id', 'number_strands'), [('A', '8')])
        self.assertEqual([r for r in table(out, '_struct_sheet_order', 'range_id_1', 'range_id_2') if '2' in r], [])
        self.assertEqual([r for r in table(out, '_pdbx_struct_sheet_hbond', 'range_id_1', 'range_id_2') if '2' in r],
                         [])

    def test_sequences_lose_removed_residues(self):
        text = entry('1ejg')
        out = run_tool(mmcif_delres, text, (1, 10, 1))
        self.assertEqual(table(out, '_entity_poly_seq', 'num')[0], ('11',))
        code = table(text, '_entity_poly', 'pdbx_seq_one_letter_code')[0][0]
        self.assertEqual(table(out, '_entity_poly', 'pdbx_seq_one_letter_code')[0][0], code[10:])
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'seq_id')[0], ('11',))
        before = table(text, '_struct_ref_seq', 'seq_align_beg', 'db_align_beg')[0]
        self.assertEqual(table(out, '_struct_ref_seq', 'seq_align_beg', 'db_align_beg'),
                         [('11', str(int(before[1]) + 10))])

    def test_models(self):
        """1D3Z: the validation reports name atoms of each NMR model."""
        text = entry('1d3z')
        out = run_tool(mmcif_selmodel, text, [1])
        for category in ('_pdbx_validate_close_contact', '_pdbx_validate_planes', '_pdbx_validate_torsion'):
            self.assertTrue(rows(text, category), category)
            self.assertLessEqual({m for (m,) in table(out, category, 'PDB_model_num')}, {'1'}, category)

    def test_alternate_locations(self):
        """1EJG: the validation reports name conformers; the kept ones lose their label, as the atoms do."""
        text = entry('1ejg')
        columns = ('label_alt_id_1', 'label_alt_id_2', 'label_alt_id_3')
        self.assertTrue(any(a not in '.?' for r in table(text, '_pdbx_validate_rmsd_angle', *columns) for a in r))
        out = run_tool(mmcif_selaltloc, text, None)
        found = table(out, '_pdbx_validate_rmsd_angle', *columns)
        self.assertTrue(found)
        self.assertEqual([r for r in found if any(a not in '.?' for a in r)], [])

    def test_reference_sequences(self):
        """The alignments of a molecule with no atoms left go, with their differences."""
        out = run_tool(mmcif_selhetatm, entry('1stp'))  # the alignment's ends have no atoms in the input
        self.assertEqual(rows(out, '_struct_ref'), [])
        self.assertEqual(rows(out, '_struct_ref_seq'), [])
        out = run_tool(mmcif_selhetatm, entry('1kx5'))
        self.assertEqual(rows(out, '_struct_ref_seq_dif'), [])

    def test_coordination(self):
        """4HHB: the coordination spheres of the irons go with the hemes, and so does the order of their atoms."""
        out = run_tool(mmcif_delhetatm, entry('4hhb'))
        self.assertEqual(rows(out, '_pdbx_nonpoly_atom_coordination_sphere'), [])
        self.assertEqual(rows(out, '_pdbx_nonpoly_atom_coordination_sphere_order'), [])

    def test_kind_of_residue(self):
        """6VXX: _pdbx_entity_instance_feature names NAG without a chain."""
        text = entry('6vxx')
        self.assertEqual(table(run_tool(mmcif_selchain, text, ['A']), '_pdbx_entity_instance_feature', 'comp_id'),
                         [('NAG',)])
        self.assertEqual(rows(run_tool(mmcif_delhetatm, text), '_pdbx_entity_instance_feature'), [])

    def test_unobserved_residues_stay(self):
        """Removing atoms never removes a residue that had none."""
        text = entry('1stp')
        out = run_tool(mmcif_delresname, text, ['HOH'])
        self.assertEqual(len(rows(out, '_pdbx_unobs_or_zero_occ_residues')),
                         len(rows(text, '_pdbx_unobs_or_zero_occ_residues')))
        self.assertEqual(len(rows(out, '_pdbx_poly_seq_scheme')), len(rows(text, '_pdbx_poly_seq_scheme')))


    def test_unobserved_atoms_go_with_their_residue(self):
        """2RH1: ASP 29 has no side chain; the rows of its missing atoms go when the residue does."""
        text = entry('2rh1')
        def asp29(t):
            return [r for r in table(t, '_pdbx_unobs_or_zero_occ_atoms', 'auth_seq_id', 'auth_atom_id') if r[0] == '29']
        self.assertEqual(len(asp29(text)), 3)
        self.assertEqual(asp29(run_tool(mmcif_delres, text, (29, 29, 1))), [])
        self.assertEqual(asp29(run_tool(mmcif_delres, text, (30, 30, 1))), asp29(text))

    def test_model_templates(self):
        """AlphaFold DB: the templates and the reference of a molecule with no atoms left go."""
        out = run_tool(mmcif_delchain, entry('af-p69905-f1'), ['A'])
        for category in ('_ma_target_ref_db_details', '_ma_template_details', '_ma_template_ref_db_details'):
            self.assertTrue(rows(entry('af-p69905-f1'), category), category)
            self.assertEqual(rows(out, category), [], category)


# Tables found by the stress test (PDBx dictionary, item-linked groups), added to wwpdb_like.cif:
# chain A is the polymer (residues 1-3, author 10, 11, 11A), B the sulfate, C the waters (author 301, 302).
MORE_TABLES = """loop_
_pdbx_distant_solvent_atoms.id
_pdbx_distant_solvent_atoms.PDB_model_num
_pdbx_distant_solvent_atoms.auth_atom_id
_pdbx_distant_solvent_atoms.label_alt_id
_pdbx_distant_solvent_atoms.auth_asym_id
_pdbx_distant_solvent_atoms.auth_comp_id
_pdbx_distant_solvent_atoms.auth_seq_id
_pdbx_distant_solvent_atoms.PDB_ins_code
1 1 O ? A HOH 302 ?
#
_pdbx_coordinate_model.asym_id A
_pdbx_coordinate_model.type 'CA ATOMS ONLY'
#
_refine_ls_restr_ncs.pdbx_ordinal 1
_refine_ls_restr_ncs.pdbx_asym_id A
_refine_ls_restr_ncs.pdbx_auth_asym_id A
#
loop_
_struct_ncs_dom_lim.dom_id
_struct_ncs_dom_lim.beg_label_asym_id
_struct_ncs_dom_lim.beg_label_seq_id
_struct_ncs_dom_lim.beg_auth_asym_id
_struct_ncs_dom_lim.beg_auth_seq_id
_struct_ncs_dom_lim.end_label_asym_id
_struct_ncs_dom_lim.end_label_seq_id
_struct_ncs_dom_lim.end_auth_asym_id
_struct_ncs_dom_lim.end_auth_seq_id
1 A 1 A 10 A 2 A 11
#
loop_
_pdbx_sifts_unp_segments.entity_id
_pdbx_sifts_unp_segments.asym_id
_pdbx_sifts_unp_segments.seq_id_start
_pdbx_sifts_unp_segments.seq_id_end
1 A 1 3
#
loop_
_pdbx_sifts_xref_db.entity_id
_pdbx_sifts_xref_db.asym_id
_pdbx_sifts_xref_db.seq_id
_pdbx_sifts_xref_db.mon_id
1 A 1 MET
1 A 2 SER
1 A 3 GLY
#
"""

# One molecule in two chains: B has no atoms for residue 3 (unobserved), A has.
TWO_COPIES = """data_2CPY
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 MET
1 2 SER
1 3 GLY
#
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.auth_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
A 1 1 MET 1 1 MET A
A 1 2 SER 2 2 SER A
A 1 3 GLY 3 3 GLY A
B 1 1 MET 1 1 MET B
B 1 2 SER 2 2 SER B
B 1 3 GLY 3 ? ? B
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N MET A 1 1 1 A N 1
ATOM 2 N SER A 1 2 2 A N 1
ATOM 3 N GLY A 1 3 3 A N 1
ATOM 4 N MET B 1 1 1 B N 1
ATOM 5 N SER B 1 2 2 B N 1
#
"""

# A residue deleted from the construct (_struct_ref_seq_dif: no number, no name) in a chain with a water.
DELETION = """data_DEL
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
1 1 A 1 2 1 2
#
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.mon_id
_struct_ref_seq_dif.pdbx_pdb_strand_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.pdbx_auth_seq_num
_struct_ref_seq_dif.details
_struct_ref_seq_dif.pdbx_ordinal
1 ? A ? ? deletion 1
1 SER A 2 2 conflict 2
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
ATOM 1 N MET A 1 1 1 A N
ATOM 2 N SER A 1 2 2 A N
HETATM 3 O HOH B 2 . 101 A O
#
"""

# Validation rows of two models; "every third residue" (counted over the file) removes other residues in each.
MODELS_DIFFER = """data_MOD
loop_
_pdbx_validate_torsion.id
_pdbx_validate_torsion.PDB_model_num
_pdbx_validate_torsion.auth_asym_id
_pdbx_validate_torsion.auth_comp_id
_pdbx_validate_torsion.auth_seq_id
_pdbx_validate_torsion.phi
_pdbx_validate_torsion.psi
1 1 A MET 1 -60 -40
2 1 A SER 2 -60 -40
3 2 A MET 1 -60 -40
4 2 A SER 2 -60 -40
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N MET A 1 1 1 MET A N 1
ATOM 2 N SER A 1 2 2 SER A N 1
ATOM 3 N MET A 1 1 1 MET A N 2
ATOM 4 N SER A 1 2 2 SER A N 2
#
"""

# _struct_mon_prot_cis and the base pairs name the model with other columns than PDB_model_num.
MODEL_COLUMNS = """loop_
_struct_mon_prot_cis.pdbx_id
_struct_mon_prot_cis.label_comp_id
_struct_mon_prot_cis.label_seq_id
_struct_mon_prot_cis.label_asym_id
_struct_mon_prot_cis.pdbx_PDB_model_num
1 ALA 1 A 1
2 ALA 1 A 2
#
loop_
_ndb_struct_na_base_pair.model_number
_ndb_struct_na_base_pair.i_label_asym_id
_ndb_struct_na_base_pair.i_label_comp_id
_ndb_struct_na_base_pair.i_label_seq_id
_ndb_struct_na_base_pair.j_label_asym_id
_ndb_struct_na_base_pair.j_label_comp_id
_ndb_struct_na_base_pair.j_label_seq_id
1 A ALA 1 A ALA 1
2 A ALA 1 A ALA 1
#
"""


class TestMoreTables(unittest.TestCase):

    def setUp(self):
        self.text = read('wwpdb_like.cif') + MORE_TABLES
        self.assertEqual(_refs.problems(source(self.text)), [])

    def test_polymer_gone(self):
        out = run_tool(mmcif_selhetatm, self.text)
        for category in ('_pdbx_coordinate_model', '_refine_ls_restr_ncs', '_struct_ncs_dom_lim',
                         '_pdbx_sifts_unp_segments', '_pdbx_sifts_xref_db'):
            self.assertEqual(rows(out, category), [], category)
        self.assertEqual(len(rows(out, '_pdbx_distant_solvent_atoms')), 1)

    def test_residue_gone(self):
        out = run_tool(mmcif_delres, self.text, (10, 10, 1))
        self.assertEqual(table(out, '_struct_ncs_dom_lim', 'beg_label_seq_id', 'beg_auth_seq_id'), [('2', '11')])
        self.assertEqual(table(out, '_pdbx_sifts_unp_segments', 'seq_id_start', 'seq_id_end'), [('2', '3')])
        self.assertEqual(table(out, '_pdbx_sifts_xref_db', 'seq_id'), [('2',), ('3',)])
        self.assertEqual(_refs.problems(source(out), _refs.look(source(self.text))), [])

    def test_solvent(self):
        self.assertEqual(rows(run_tool(mmcif_delresname, self.text, ['HOH']), '_pdbx_distant_solvent_atoms'), [])
        out = run_tool(mmcif_rplresname, self.text, ('HOH', 'WAT'))
        self.assertEqual(table(out, '_pdbx_distant_solvent_atoms', 'auth_comp_id'), [('WAT',)])

    def test_chain_renamed(self):
        out = run_tool(mmcif_chain, self.text, 'Z')
        self.assertEqual(table(out, '_refine_ls_restr_ncs', 'pdbx_auth_asym_id'), [('Z',)])
        self.assertEqual(table(out, '_struct_ncs_dom_lim', 'beg_auth_asym_id', 'end_auth_asym_id'), [('Z', 'Z')])
        self.assertEqual(table(out, '_pdbx_distant_solvent_atoms', 'auth_asym_id'), [('Z',)])

    def test_unobserved_position_of_a_kept_chain(self):
        """Removing chain A leaves residue 3 without atoms, but chain B still lists it (unobserved)."""
        out = run_tool(mmcif_selchain, TWO_COPIES, ['B'])
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',), ('3',)])
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'asym_id', 'seq_id'), [('B', '1'), ('B', '2'), ('B', '3')])
        out = run_tool(mmcif_delres, TWO_COPIES, (3, 3, 1))  # residue 3 of A: B still lists it
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',), ('3',)])
        out = run_tool(mmcif_delres, run_tool(mmcif_selchain, TWO_COPIES, ['A']), (3, 3, 1))  # no chain keeps it
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',)])

    def test_strand_list_missing_a_chain(self):
        """9A0K: _entity_poly.pdbx_strand_id lists A, not B, of the molecule's chains: chain B alone keeps the
        row, which then lists B."""
        poly = 'loop_\n_entity_poly.entity_id\n_entity_poly.type\n_entity_poly.pdbx_strand_id\n1 polypeptide(L) {}\n#\n'
        text = TWO_COPIES.replace('data_2CPY\n', 'data_2CPY\n' + poly.format('A'))
        self.assertEqual(table(run_tool(mmcif_selchain, text, ['B']), '_entity_poly', 'pdbx_strand_id'), [('B',)])
        self.assertEqual(table(run_tool(mmcif_selchain, text, ['A']), '_entity_poly', 'pdbx_strand_id'), [('A',)])
        text = TWO_COPIES.replace('data_2CPY\n', 'data_2CPY\n' + poly.format('A,B'))
        self.assertEqual(table(run_tool(mmcif_selchain, text, ['B']), '_entity_poly', 'pdbx_strand_id'), [('B',)])
        self.assertEqual(table(run_tool(mmcif_delchain, text, ['A', 'B']), '_entity_poly', 'pdbx_strand_id'), [])

    def test_deletion_is_not_a_water(self):
        """1JJ2: a deletion names its chain only; it went with the chain's waters (whose number is null too)."""
        out = run_tool(mmcif_delhetatm, DELETION)
        self.assertEqual(table(out, '_struct_ref_seq_dif', 'details'), [('deletion',), ('conflict',)])
        out = run_tool(mmcif_selhetatm, DELETION)  # the alignment goes, and its differences with it
        self.assertEqual(rows(out, '_struct_ref_seq') + rows(out, '_struct_ref_seq_dif'), [])
        self.assertEqual(_refs.problems(source(out), _refs.look(source(DELETION))), [])

    def test_residues_of_each_model(self):
        """1D3Z: "every third residue" removes other residues in each model; a row of a model follows that
        model's residue."""
        out = run_tool(mmcif_delres, MODELS_DIFFER, (-INF, INF, 3))  # model 1's MET 1, model 2's SER 2
        self.assertEqual(table(out, '_pdbx_validate_torsion', 'PDB_model_num', 'auth_seq_id'), [('1', '2'), ('2', '1')])
        self.assertEqual(_refs.problems(source(out), _refs.look(source(MODELS_DIFFER))), [])
        stale = run_tool(mmcif_delres, MODELS_DIFFER.replace('ATOM 4 N SER A 1 2 2 SER A N 2\n', ''), (5, 5, 1))
        self.assertEqual(len(_refs.problems(source(stale))), 1)  # model 2's SER 2 has no atoms

    def test_label_ids_onto_a_residue_numbered_like_a_water(self):
        """8PJO: an unobserved residue of chain A has the author number of a water of chain A."""
        text = read('wwpdb_like.cif') + """loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_ins_code
A 1 1 MET 10 MET A .
A 1 2 SER 11 SER A .
A 1 3 GLY 11 GLY A A
A 1 4 LYS 301 ? A .
#
"""
        out = run_tool(mmcif_label2auth, text, True, False)
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'pdb_strand_id'), [('A',)] * 4)  # not C, the water's
        out = run_tool(mmcif_label2auth, text, False, True)
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'pdb_seq_num')[3], ('4',))

    def test_conformers_renamed(self):
        """3DIO: mmcif_uniqname names the conformers of an atom apart (S1, S2), as pdb_uniqname does; a row
        naming conformer A gets A's new name."""
        line = 'HETATM 16 S S   . SO4 B 2 . ? 24.112 4.801  20.737 1.00 35.20 ? 201 SO4 A S   1 \n'
        text = read('wwpdb_like.cif')
        self.assertIn(line, text)
        text = text.replace(line, line.replace(' S   . ', ' S   A ') + line.replace(' S   . ', ' S   B ').replace(
            'HETATM 16', 'HETATM 20')) + """loop_
_pdbx_validate_close_contact.id
_pdbx_validate_close_contact.PDB_model_num
_pdbx_validate_close_contact.auth_atom_id_1
_pdbx_validate_close_contact.auth_asym_id_1
_pdbx_validate_close_contact.auth_comp_id_1
_pdbx_validate_close_contact.auth_seq_id_1
_pdbx_validate_close_contact.PDB_ins_code_1
_pdbx_validate_close_contact.label_alt_id_1
_pdbx_validate_close_contact.auth_atom_id_2
_pdbx_validate_close_contact.auth_asym_id_2
_pdbx_validate_close_contact.auth_comp_id_2
_pdbx_validate_close_contact.auth_seq_id_2
_pdbx_validate_close_contact.PDB_ins_code_2
_pdbx_validate_close_contact.label_alt_id_2
_pdbx_validate_close_contact.dist
1 1 S A SO4 201 ? A O A HOH 301 ? ? 2.1
2 1 S A SO4 201 ? B O A HOH 302 ? ? 2.2
#
"""
        out = run_tool(mmcif_uniqname, text)
        self.assertEqual([a['auth_atom_id'] for a in rows(out) if a['auth_seq_id'] == '201'], ['S1', 'S2', 'O1'])
        self.assertEqual(table(out, '_pdbx_validate_close_contact', 'auth_atom_id_1', 'auth_atom_id_2'),
                         [('S1', 'O1'), ('S2', 'O1')])

    def test_alignment_without_chains(self):
        """9A0K (integrative models): _struct_ref_seq names positions of the molecule, not of a chain."""
        text = read('wwpdb_like.cif') + """_struct_ref.id 1
_struct_ref.entity_id 1
#
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
_struct_ref_seq.db_align_beg
_struct_ref_seq.db_align_end
1 1 1 3 101 103
#
loop_
_struct_ref_seq_dif.pdbx_ordinal
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.mon_id
1 1 1 MET
2 1 3 GLY
#
"""
        out = run_tool(mmcif_delres, text, (10, 10, 1))  # residue 1 (author 10)
        self.assertEqual(table(out, '_struct_ref_seq', 'seq_align_beg', 'seq_align_end', 'db_align_beg', 'db_align_end'),
                         [('2', '3', '102', '103')])
        self.assertEqual(table(out, '_struct_ref_seq_dif', 'seq_num'), [('3',)])
        out = run_tool(mmcif_selhetatm, text)
        self.assertEqual(rows(out, '_struct_ref_seq'), [])
        self.assertEqual(rows(out, '_struct_ref_seq_dif'), [])

    def test_model_columns(self):
        text = read('nmr_models.cif') + MODEL_COLUMNS
        out = run_tool(mmcif_selmodel, text, [1])
        self.assertEqual(table(out, '_struct_mon_prot_cis', 'pdbx_PDB_model_num'), [('1',)])
        self.assertEqual(table(out, '_ndb_struct_na_base_pair', 'model_number'), [('1',)])


TLS_AUTHOR_IDS = """loop_
_pdbx_refine_tls_group.id
_pdbx_refine_tls_group.beg_auth_asym_id
_pdbx_refine_tls_group.beg_auth_seq_id
_pdbx_refine_tls_group.end_auth_asym_id
_pdbx_refine_tls_group.end_auth_seq_id
_pdbx_refine_tls_group.beg_label_asym_id
_pdbx_refine_tls_group.beg_label_seq_id
_pdbx_refine_tls_group.end_label_asym_id
_pdbx_refine_tls_group.end_label_seq_id
1 A 10 A 11 ? ? ? ?
#
"""

LINKING_ATOM = """loop_
_pdbx_modification_feature.ordinal
_pdbx_modification_feature.label_comp_id
_pdbx_modification_feature.label_asym_id
_pdbx_modification_feature.label_seq_id
_pdbx_modification_feature.label_alt_id
_pdbx_modification_feature.auth_comp_id
_pdbx_modification_feature.auth_asym_id
_pdbx_modification_feature.auth_seq_id
_pdbx_modification_feature.PDB_ins_code
_pdbx_modification_feature.comp_id_linking_atom
_pdbx_modification_feature.category
1 SER A 2 A SER A 11 ? OG Glycosylation
2 MET A 1 ? MET A 10 ? . 'Named protein modification'
#
"""

# A molecule's sequence and an alignment that names no chain (integrative models), one chain of four residues.
CHAINLESS = """data_CHL
_struct_ref.id 1
_struct_ref.entity_id 1
#
_struct_ref_seq.align_id 1
_struct_ref_seq.ref_id 1
_struct_ref_seq.seq_align_beg 1
_struct_ref_seq.seq_align_end 4
_struct_ref_seq.db_align_beg 101
_struct_ref_seq.db_align_end 104
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 MET
1 2 SER
1 3 GLY
1 4 ALA
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N MET A 1 1 1 A 1
ATOM 2 N SER A 1 2 2 A 1
ATOM 3 N GLY A 1 3 3 A 1
ATOM 4 N ALA A 1 4 4 A 1
#
"""

# Assemblies: 1 has two copies (operations 1 and 2) of chains A and B (protein), C (a sugar, not counted) and D (a
# heme, author chain A); 2 has free-text details; 3 has a count that is not the number of its polymer chains.
ASSEMBLIES = """data_ASM
loop_
_entity.id
_entity.type
1 polymer
2 branched
3 non-polymer
#
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 1
C 2
D 3
#
loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.oligomeric_details
_pdbx_struct_assembly.oligomeric_count
1 Tetrameric 4
2 helical    2
3 dimeric    5
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 (1-2) A,B,C,D
2 1     A
2 2     B,D
3 1     A,B
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N  MET A 1 1 1 A N  1
ATOM   2 N  MET B 1 1 1 B N  1
HETATM 3 C1 NAG C 2 . 1 C C1 1
HETATM 4 FE HEM D 3 . 1 A FE 1
#
"""


class TestAssemblies(unittest.TestCase):
    """_pdbx_struct_assembly.oligomeric_count follows the polymer chains its lists keep (found by a manual test
    on 4HHB after the 0.2.0 release: one chain left, 'tetrameric')."""

    def counts(self, text):
        return table(text, '_pdbx_struct_assembly', 'id', 'oligomeric_count', 'oligomeric_details')

    def test_chains_removed(self):
        out = run_tool(mmcif_selchain, ASSEMBLIES, ['A'])
        self.assertEqual(table(out, '_pdbx_struct_assembly_gen', 'asym_id_list'), [('A,D',), ('A',), ('D',), ('A',)])
        self.assertEqual(self.counts(out), [('1', '2', 'dimeric'), ('2', '1', 'helical'), ('3', '5', 'dimeric')])

    def test_sugars_and_ligands_are_not_counted(self):
        out = run_tool(mmcif_delresname, ASSEMBLIES, ['NAG'])
        self.assertEqual(table(out, '_pdbx_struct_assembly_gen', 'asym_id_list')[0], ('A,B,D',))
        self.assertEqual(self.counts(out), self.counts(ASSEMBLIES))

    def test_no_polymer_left(self):
        out = run_tool(mmcif_selhetatm, ASSEMBLIES)
        self.assertEqual(self.counts(out), [('1', '0', '?'), ('2', '0', 'helical')])

    def test_split_files(self):
        files = split_files(ASSEMBLIES)
        self.assertEqual(self.counts(files['A']), [('1', '2', 'dimeric'), ('2', '1', 'helical'), ('3', '5', 'dimeric')])
        self.assertEqual(self.counts(files['B']), [('1', '2', 'dimeric'), ('2', '1', 'helical'), ('3', '5', 'dimeric')])

    def test_words(self):
        self.assertEqual([_refs._oligomer(n) for n in (0, 1, 2, 12, 20, 21, 89)],
                         ['?', 'monomeric', 'dimeric', 'dodecameric', 'eicosameric', '21-meric', '89-meric'])
        self.assertEqual([_refs._operations(e) for e in ('1', '1,2,5', '(1-60)', '(1-60)(61-88)', '', '(1-')],
                         [1, 3, 60, 1680, None, None])


class TestChainedEdits(unittest.TestCase):
    """Found by running tools one after another (tests/test_chains.py on the stress-test entries)."""

    def test_position_an_edit_removed_is_not_unobserved(self):
        """1RRU: a chain cut by an earlier edit has no atoms at the positions cut, but no longer lists them."""
        text = TWO_COPIES.replace('ATOM 4 N MET B 1 1 1 B', 'ATOM 4 N MET B 1 1 11 B').replace(
            'ATOM 5 N SER B 1 2 2 B', 'ATOM 5 N SER B 1 2 12 B').replace('B 1 1 MET 1 1 MET B', 'B 1 1 MET 11 11 MET B')
        out = run_tool(mmcif_delres, text, (1, 1, 1))  # residue 1 of A: B still has atoms there
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',), ('3',)])
        out = run_tool(mmcif_delres, out, (11, 11, 1))  # and of B: no chain lists it
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('2',), ('3',)])
        self.assertEqual(table(out, '_pdbx_poly_seq_scheme', 'asym_id', 'seq_id'),
                         [('A', '2'), ('A', '3'), ('B', '2'), ('B', '3')])

    def test_position_without_atoms_goes_with_the_chains_listing_it(self):
        """1R6Z: residue 3 of A removed, B (unobserved there) still lists it; once B goes too, nothing does."""
        out = run_tool(mmcif_selchain, run_tool(mmcif_delres, TWO_COPIES, (3, 3, 1)), ['A'])
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',)])
        out = run_tool(mmcif_selchain, run_tool(mmcif_delres, TWO_COPIES, (3, 3, 1)), ['B'])
        self.assertEqual(table(out, '_entity_poly_seq', 'num'), [('1',), ('2',), ('3',)])

    def test_one_letter_lines_break_between_residues(self):
        """3RUN: the rewritten one-letter code was cut every 80 characters, inside (CCS) too; the next tool read
        the cut code with its line break, so one removal and the same removal in two steps differed."""
        n = 31  # G and 30 MSE: 151 characters
        seq = ''.join('1 {} {}\n'.format(i, 'GLY' if i == 1 else 'MSE') for i in range(1, n + 1))
        atoms = ''.join('ATOM {0} N {1} A 1 {0} {0} A 1\n'.format(i, 'GLY' if i == 1 else 'MSE') for i in range(1, n + 1))
        code = 'G' + '(MSE)' * (n - 1)
        text = ('data_MSE\nloop_\n_entity_poly.entity_id\n_entity_poly.pdbx_seq_one_letter_code\n'
                '_entity_poly.pdbx_seq_one_letter_code_can\n1\n;{}\n;\n{}\n#\n'.format(
                    code[:80] + '\n' + code[80:], 'G' + 'M' * (n - 1)) +
                'loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n' + seq + '#\n' +
                CHAINLESS[CHAINLESS.index('loop_\n_atom_site'):].replace('ATOM 1 N MET A 1 1 1 A 1\nATOM 2 N SER A 1 2 2 A 1\n'
                                                                      'ATOM 3 N GLY A 1 3 3 A 1\nATOM 4 N ALA A 1 4 4 A 1\n',
                                                                      atoms))
        once = run_tool(mmcif_delres, text, (30, 31, 1))
        twice = run_tool(mmcif_delres, run_tool(mmcif_delres, text, (31, 31, 1)), (30, 30, 1))
        got = table(once, '_entity_poly', 'pdbx_seq_one_letter_code')[0][0]
        self.assertEqual(got.replace('\n', ''), 'G' + '(MSE)' * (n - 3))
        self.assertTrue(all(len(line) <= 80 and line.endswith((')', 'G')) for line in got.split('\n')), got)
        self.assertEqual(rows(twice, '_entity_poly')[0].values, rows(once, '_entity_poly')[0].values)

    def test_alignment_without_chains_after_two_edits(self):
        """9A8A: a position removed by an earlier edit, inside the alignment, is not unobserved."""
        out = run_tool(mmcif_delres, CHAINLESS, (2, 2, 1))
        self.assertEqual(table(out, '_struct_ref_seq', 'seq_align_beg', 'seq_align_end', 'db_align_beg', 'db_align_end'),
                         [('1', '4', '101', '104')])
        out = run_tool(mmcif_delres, out, (1, 1, 1))
        self.assertEqual(table(out, '_struct_ref_seq', 'seq_align_beg', 'seq_align_end', 'db_align_beg', 'db_align_end'),
                         [('3', '4', '103', '104')])

    def test_range_named_by_author_ids(self):
        """4DV6: a TLS group with '?' label ids names its residues by their author ids, and is trimmed by them."""
        text = read('wwpdb_like.cif') + TLS_AUTHOR_IDS
        self.assertEqual(_refs.problems(source(text)), [])
        out = run_tool(mmcif_delres, text, (10, 10, 1))
        self.assertEqual(table(out, '_pdbx_refine_tls_group', 'beg_auth_seq_id', 'end_auth_seq_id', 'beg_label_seq_id'),
                         [('11', '11', '?')])
        self.assertEqual(_refs.problems(source(out), _refs.look(source(text))), [])
        self.assertEqual(rows(run_tool(mmcif_delchain, text, ['A']), '_pdbx_refine_tls_group'), [])

    def test_modification_follows_its_linking_atom(self):
        """1X6Z: a modification whose bond's atom is gone goes; one with no linking atom follows its residue."""
        text = read('wwpdb_like.cif') + LINKING_ATOM
        self.assertEqual(_refs.problems(source(text)), [])
        out = run_tool(mmcif_selatom, text, ['N', 'CA', 'C', 'O'])
        self.assertEqual(table(out, '_pdbx_modification_feature', 'ordinal'), [('2',)])
        out = run_tool(mmcif_selaltloc, text, 'A')  # the OG of conformer A stays
        self.assertEqual(table(out, '_pdbx_modification_feature', 'ordinal', 'label_alt_id'), [('1', '.'), ('2', '?')])


@unittest.skipUnless(REAL, SKIP)
class TestDelmeta(unittest.TestCase):

    def test_parents_kept(self):
        """What the kept tables point to is kept: link types, the ligands' scheme, the EM tables."""
        out = run_tool(mmcif_delmeta, run_tool(mmcif_selchain, entry('4hhb'), ['A']))
        self.assertTrue(rows(out, '_struct_conn_type'))
        labels = {a['label_asym_id'] for a in rows(out)}
        scheme = {a for (a,) in table(out, '_pdbx_nonpoly_scheme', 'asym_id')}
        self.assertTrue(scheme)
        self.assertLessEqual(scheme, labels)
        out = run_tool(mmcif_delmeta, entry('6vxx'))
        for category in ('_em_3d_reconstruction', '_em_image_processing', '_em_image_recording', '_em_imaging',
                         '_em_specimen', '_em_experiment'):
            self.assertTrue(rows(out, category), category)
        self.assertNotIn('_em_imaging.citation_id', out)  # _citation is deleted

    def test_model_parents_kept(self):
        """In a ModelCIF model, the model numbers point to _ma_model_list and the chains to
        _ma_target_entity_instance (gemmi's parent check with the ModelCIF dictionary)."""
        out = run_tool(mmcif_delmeta, entry('af-p69905-f1'))
        models = {r for (r,) in table(out, '_ma_model_list', 'ordinal_id')}
        self.assertTrue(models)
        self.assertLessEqual({a['pdbx_PDB_model_num'] for a in rows(out)}, models)
        self.assertEqual(table(out, '_struct_asym', 'id'), table(out, '_ma_target_entity_instance', 'asym_id'))
        entities = {e for (e,) in table(out, '_entity', 'id')}
        self.assertLessEqual({e for (e,) in table(out, '_ma_target_entity_instance', 'entity_id')},
                             {e for (e,) in table(out, '_ma_target_entity', 'entity_id')})
        self.assertLessEqual({e for (e,) in table(out, '_ma_target_entity', 'entity_id')}, entities)
        data = {d for (d,) in table(out, '_ma_data', 'id')}
        self.assertLessEqual({d for (d,) in table(out, '_ma_model_list', 'data_id')}, data)
        self.assertLessEqual({d for (d,) in table(out, '_ma_target_entity', 'data_id')}, data)
        self.assertEqual(rows(out, '_ma_qa_metric_local'), [])


@unittest.skipUnless(REAL, SKIP)
class TestValidate(unittest.TestCase):

    def test_metadata_out_of_step(self):
        text = entry('4hhb')
        report = mmcif_validate.validate(io.StringIO(text, newline=''))
        self.assertEqual(report.count('WARNING'), 0)
        def renumber(row):
            if row['id'] == 'HELX_P1':
                row['beg_auth_seq_id'] = '300'
            return row
        stale = roundtrip(text, _cif.ALL, edit_rows(renumber, '_struct_conf'))
        self.assertEqual(mmcif_validate.validate(io.StringIO(stale, newline='')).count('WARNING'), 1)

    def test_model_out_of_step(self):
        text = entry('1d3z')
        def move(row):
            if row['PDB_model_num'] == '2':
                row['PDB_model_num'] = '99'
            return row
        stale = roundtrip(text, _cif.ALL, edit_rows(move, '_pdbx_validate_planes'))
        moved = len([r for r in rows(text, '_pdbx_validate_planes') if r['PDB_model_num'] == '2'])
        self.assertTrue(moved)
        found = [m for c, k, m in _refs.problems(source(stale)) if c == '_pdbx_validate_planes']
        self.assertEqual(len(found), moved)
        self.assertIn('model 99 has no atoms', found[0])

    def test_core_tables_of_an_entry_cut_to_its_atoms(self):
        atoms_only = run_tool(mmcif_keepcat, entry('4hhb'), ['_atom_site'])
        kinds = warning_kinds(atoms_only)
        self.assertEqual(kinds, {'core table': 6})

    def test_label_numbers_off_the_sequence(self):
        shifted = run_tool(mmcif_shiftres, entry('4hhb'), -1000, scheme='label')
        kinds = warning_kinds(shifted)
        self.assertEqual(set(kinds), {'sequence'})
        self.assertEqual(kinds['sequence'], 574)  # every residue of the four chains


# A small file whose core tables describe all its atoms: a dipeptide (chain A) and a heme (chain B).
DESCRIBED = """data_DSC
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
#
_entity_poly.entity_id   1
_entity_poly.type        polypeptide(L)
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 MET
1 2 GLY
#
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
#
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.auth_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
A 1 1 MET 1 1 MET A
A 1 2 GLY 2 2 GLY A
#
loop_
_chem_comp.id
_chem_comp.type
MET 'L-peptide linking'
GLY 'peptide linking'
HEM non-polymer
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
ATOM   1 N  N  . MET A 1 1 ? 0.0 0.0 0.0 1.00 10.00 1   MET A N  1
ATOM   2 N  N  . GLY A 1 2 ? 1.0 0.0 0.0 1.00 10.00 2   GLY A N  1
HETATM 3 FE FE . HEM B 2 . ? 5.0 0.0 0.0 1.00 10.00 101 HEM A FE 1
#
"""


def warning_kinds(text):
    """{kind: count} of mmcif_validate's warnings on text."""
    report = mmcif_validate.validate(io.StringIO(text, newline=''))
    assert report.count('ERROR') == 0, report.lines()
    return {kind: count for kind, (count, level, _) in report.kinds.items() if level == 'WARNING'}


class TestValidateMolecules(unittest.TestCase):
    """mmcif_validate's warnings for molecules the file does not describe (after the 0.2.1 manual tests)."""

    def test_described(self):
        self.assertEqual(warning_kinds(DESCRIBED), {})

    def test_atoms_only(self):
        atoms = DESCRIBED[DESCRIBED.index('loop_\n_atom_site.'):]
        self.assertEqual(warning_kinds('data_DSC\n' + atoms), {'core table': 6})
        ligand = '\n'.join(l for l in atoms.splitlines() if not l.startswith('ATOM')) + '\n'
        report = mmcif_validate.validate(io.StringIO('data_DSC\n' + ligand, newline=''))
        missing = [m for kind, (_, _, messages) in report.kinds.items() for m in messages if kind == 'core table']
        self.assertEqual([m.split(':')[0] for m in missing], ['no _entity', 'no _struct_asym', 'no _chem_comp'])

    def test_entity_not_described(self):
        self.assertEqual(warning_kinds(DESCRIBED.replace('1 polymer\n2 non-polymer\n', '1 polymer\n')),
                         {'entity': 1})

    def test_chain_not_described(self):
        self.assertEqual(warning_kinds(DESCRIBED.replace('A 1\nB 2\n', 'A 1\n')), {'chain': 1})
        self.assertEqual(warning_kinds(DESCRIBED.replace('A 1\nB 2\n', 'A 1\nB 1\n')), {'chain': 1})
        self.assertEqual(warning_kinds(DESCRIBED.replace('A 1\nB 2\n', 'A 1\nA 2\n').replace(' HEM B 2 ', ' HEM A 2 ')),
                         {'chain': 1})  # one label chain for two molecules

    def test_residue_not_described(self):
        renamed = DESCRIBED.replace('GLY A 1 2 ? 1.0', 'ALA A 1 2 ? 1.0').replace('2   GLY A N', '2   ALA A N')
        self.assertEqual(warning_kinds(renamed), {'sequence': 1, 'scheme': 1, 'component': 1})


if __name__ == '__main__':
    unittest.main()
