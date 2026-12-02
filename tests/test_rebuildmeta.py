"""
Tests of mmcif_rebuildmeta (PLAN.md §18.2): the core tables a file lacks are built from its atoms, and the
label ids too when the file has none.

The tests on real entries are skipped unless they have been fetched with `python tests/fetch_real.py`.
"""

import io
import os
import unittest

from support import read_path, real_entries, rows, run_tool  # noqa: E402

from mmciftools import _atoms, _cif, mmcif_keepcat, mmcif_rebuildmeta, mmcif_validate  # noqa: E402

REAL = {os.path.basename(p).split('.')[0]: p for p in real_entries()}
SKIP = 'real entries not fetched (run: python tests/fetch_real.py)'
LABELS = ('label_asym_id', 'label_entity_id', 'label_seq_id', 'label_comp_id', 'label_atom_id')

HEADER = """data_RBM
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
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
"""

# Two copies of a protein modelled over different ranges (A 1-3, B 2-4) with a selenomethionine (HETATM, at the
# start of B), a heme, and the waters of each chain; author ids only. Bonded atoms are 1 A apart.
COPIES = HEADER + """ATOM   1  N  0.0 0.0 0.0 1.00 10.00 1   MET A N  1
ATOM   2  C  2.0 0.0 0.0 1.00 10.00 1   MET A C  1
HETATM 3  N  3.0 0.0 0.0 1.00 10.00 2   MSE A N  1
HETATM 4  SE 4.0 0.0 0.0 1.00 10.00 2   MSE A SE 1
HETATM 5  C  5.0 0.0 0.0 1.00 10.00 2   MSE A C  1
ATOM   6  N  6.0 0.0 0.0 1.00 10.00 3   GLY A N  1
ATOM   7  C  8.0 0.0 0.0 1.00 10.00 3   GLY A C  1
HETATM 8  FE 9.0 0.0 0.0 1.00 10.00 101 HEM A FE 1
HETATM 9  O  40.0 0.0 0.0 1.00 10.00 201 HOH A O  1
HETATM 10 N  0.0 50.0 0.0 1.00 10.00 2   MSE B N  1
HETATM 11 SE 1.0 50.0 0.0 1.00 10.00 2   MSE B SE 1
HETATM 12 C  2.0 50.0 0.0 1.00 10.00 2   MSE B C  1
ATOM   13 N  3.0 50.0 0.0 1.00 10.00 3   GLY B N  1
ATOM   14 C  5.0 50.0 0.0 1.00 10.00 3   GLY B C  1
ATOM   15 N  6.0 50.0 0.0 1.00 10.00 4   ALA B N  1
ATOM   16 C  8.0 50.0 0.0 1.00 10.00 4   ALA B C  1
HETATM 17 O  40.0 50.0 0.0 1.00 10.00 202 HOH B O  1
#
"""


def rebuilt(text):
    return run_tool(mmcif_rebuildmeta, text)


def table(text, category, *columns):
    return [tuple(r.get(c) for c in columns) for r in rows(text, category)]


def values(text, category='_atom_site'):
    return [tuple(r.values) for r in rows(text, category)]


def warnings(text):
    report = mmcif_validate.validate(io.StringIO(text, newline=''))
    assert report.count('ERROR') == 0, report.lines()
    return report.count('WARNING')


def without_labels(text):
    """text with the label columns of _atom_site removed."""
    def events():
        loop = None
        for ev in _cif.parse(io.StringIO(text, newline=''), _atoms.ATOM_SITE):
            if type(ev) is _cif.Loop:
                loop = ev.with_columns([c for c in ev.columns if c not in LABELS])
                yield loop
            elif type(ev) is _cif.Row:
                yield ev.moved(loop)
            else:
                yield ev
    out = io.StringIO()
    _cif.write(events(), out)
    return out.getvalue()


class TestRebuild(unittest.TestCase):

    def test_tables_from_atoms_without_labels(self):
        out = rebuilt(COPIES)
        self.assertEqual(warnings(out), 0)
        atoms = list(dict.fromkeys(table(out, '_atom_site', 'label_asym_id', 'label_entity_id', 'label_seq_id',
                                         'label_comp_id')))
        self.assertEqual(atoms, [('A', '1', '1', 'MET'), ('A', '1', '2', 'MSE'), ('A', '1', '3', 'GLY'),
                                 ('B', '2', '.', 'HEM'), ('C', '3', '.', 'HOH'), ('D', '1', '2', 'MSE'),
                                 ('D', '1', '3', 'GLY'), ('D', '1', '4', 'ALA'), ('E', '3', '.', 'HOH')])
        self.assertEqual(table(out, '_entity', 'id', 'type', 'pdbx_number_of_molecules'),
                         [('1', 'polymer', '2'), ('2', 'non-polymer', '1'), ('3', 'water', '2')])
        self.assertEqual(table(out, '_entity_poly_seq', 'num', 'mon_id'),
                         [('1', 'MET'), ('2', 'MSE'), ('3', 'GLY'), ('4', 'ALA')])  # the residues of both copies
        poly = rows(out, '_entity_poly')[0]
        self.assertEqual((poly['type'], poly['nstd_monomer'], poly['pdbx_seq_one_letter_code'],
                          poly['pdbx_seq_one_letter_code_can'], poly['pdbx_strand_id']),
                         ('polypeptide(L)', 'yes', 'M(MSE)GA', 'MXGA', 'A,B'))
        self.assertEqual(table(out, '_struct_asym', 'id', 'entity_id'),
                         [('A', '1'), ('B', '2'), ('C', '3'), ('D', '1'), ('E', '3')])
        types = dict(table(out, '_chem_comp', 'id', 'type'))
        self.assertEqual(types, {'ALA': 'L-peptide linking', 'GLY': 'peptide linking', 'HEM': 'non-polymer',
                                 'HOH': 'non-polymer', 'MET': 'L-peptide linking',
                                 'MSE': 'L-peptide linking'})  # from the polymer it is in
        scheme = table(out, '_pdbx_poly_seq_scheme', 'asym_id', 'seq_id', 'mon_id', 'auth_seq_num')
        self.assertIn(('A', '4', 'ALA', '?'), scheme)  # not in chain A's model
        self.assertIn(('D', '4', 'ALA', '4'), scheme)
        self.assertEqual(table(out, '_pdbx_nonpoly_scheme', 'asym_id', 'mon_id', 'pdb_seq_num', 'pdb_strand_id'),
                         [('B', 'HEM', '101', 'A'), ('C', 'HOH', '201', 'A'), ('E', 'HOH', '202', 'B')])

    def test_a_second_run_changes_nothing(self):
        out = rebuilt(COPIES)
        self.assertEqual(rebuilt(out), out)

    def test_labels_kept(self):
        out = rebuilt(COPIES)
        atoms_only = run_tool(mmcif_keepcat, out, ['_atom_site'])
        again = rebuilt(atoms_only)
        self.assertEqual(warnings(again), 0)
        self.assertEqual(values(again), values(out))  # the atoms unchanged
        for category in ('_entity', '_entity_poly_seq', '_struct_asym', '_pdbx_poly_seq_scheme', '_chem_comp'):
            self.assertEqual(values(again, category), values(out, category), category)

    def test_tables_present_stay(self):
        out = rebuilt(COPIES)
        entity = out[out.index('loop_\n_entity.id'):]
        entity = entity[:entity.index('#\n') + 2]
        edited = entity.replace(" ?     2\n", " 'my protein' 2\n")
        self.assertNotEqual(edited, entity)
        partial = run_tool(mmcif_keepcat, out, ['_atom_site']).replace('loop_\n_atom_site', edited + 'loop_\n_atom_site')
        again = rebuilt(partial)
        self.assertIn(edited, again)  # as it was
        self.assertEqual(values(again, '_struct_asym'), values(out, '_struct_asym'))

    def test_order_of_the_chain(self):
        """Author numbers out of order (an inserted domain): the sequence keeps the order of the chain."""
        fusion = HEADER + ''.join('ATOM {} N 0.0 0.0 0.0 1.00 10.00 {} {} A N 1\n'.format(i, n, name)
                                  for i, (n, name) in enumerate([(10, 'GLY'), (11, 'ALA'), (1002, 'SER'),
                                                                 (1003, 'THR'), (12, 'VAL')], 1)) + '#\n'
        out = rebuilt(fusion)
        self.assertEqual(table(out, '_entity_poly_seq', 'num', 'mon_id'),
                         [('1', 'GLY'), ('2', 'ALA'), ('3', 'SER'), ('4', 'THR'), ('5', 'VAL')])
        self.assertEqual(warnings(out), 0)

    def test_chains_without_a_name(self):
        """No author chain (MD output): a molecule starts where the author numbers start again."""
        md = HEADER + ''.join('ATOM {} N 0.0 0.0 0.0 1.00 10.00 {} {} ? N 1\n'.format(i, n, name)
                              for i, (n, name) in enumerate([(1, 'MET'), (2, 'LYS'), (3, 'GLY'), (1, 'MET'),
                                                             (2, 'LYS'), (3, 'GLY'), (1, 'ALA'), (2, 'ALA')], 1)) + '#\n'
        out = rebuilt(md)
        self.assertEqual(table(out, '_struct_asym', 'id', 'entity_id'), [('A', '1'), ('B', '1'), ('C', '2')])
        self.assertEqual(set(table(out, '_pdbx_poly_seq_scheme', 'pdb_strand_id')), {('?',)})
        self.assertEqual(warnings(out), 0)

    def test_copies_numbered_from_elsewhere(self):
        """Copies numbered 1-4 and 101-104 (fibril layers, strands of a duplex) are one entity; a chain that
        only holds part of the sequence, numbered from elsewhere, is not (two fragments of an RNA)."""
        chains = [('A', 1, 'GLY ALA SER THR'), ('B', 101, 'GLY ALA SER THR'), ('C', 201, 'ALA SER THR')]
        atoms = [(n, name, chain) for chain, first, names in chains for n, name in enumerate(names.split(), first)]
        text = HEADER + ''.join('ATOM {} N 0.0 0.0 0.0 1.00 10.00 {} {} {} N 1\n'.format(i, *a)
                                for i, a in enumerate(atoms, 1)) + '#\n'
        out = rebuilt(text)
        self.assertEqual(warnings(out), 0)
        self.assertEqual(table(out, '_struct_asym', 'id', 'entity_id'), [('A', '1'), ('B', '1'), ('C', '2')])
        self.assertEqual([r for r in table(out, '_atom_site', 'auth_asym_id', 'label_seq_id') if r[0] == 'B'],
                         [('B', '1'), ('B', '2'), ('B', '3'), ('B', '4')])

    def test_order_of_copies(self):
        """Residues that only some copies have go between their neighbours: 3-4 of chain C before 5 of
        chain B, and 1 of chain C before 2 of chain B."""
        names = {1: 'MET', 2: 'ALA', 3: 'GLY', 4: 'SER', 5: 'THR', 6: 'VAL', 7: 'LEU'}
        chains = [('A', [2, 6, 7]), ('B', [2, 5, 6, 7]), ('C', [1, 2, 3, 4, 6, 7])]
        atoms = [(n, names[n], chain) for chain, numbers in chains for n in numbers]
        text = HEADER + ''.join('ATOM {} N 0.0 0.0 0.0 1.00 10.00 {} {} {} N 1\n'.format(i, *a)
                                for i, a in enumerate(atoms, 1)) + '#\n'
        out = rebuilt(text)
        self.assertEqual(warnings(out), 0)
        self.assertEqual(table(out, '_entity_poly_seq', 'num', 'mon_id'),
                         [(str(n), names[n]) for n in range(1, 8)])

    def test_a_polymer_of_hetatm_records(self):
        """No ATOM record (L-DNA, a peptide of modified residues): residues bonded in a row are a polymer from
        three on; two bonded ones stay ligands."""
        def nucleotides(chain, names, y):
            out = []
            for n, name in enumerate(names, 1):
                out += [(n, name, chain, 'P', 10.0 * n, y), (n, name, chain, "O3'", 10.0 * n + 8.4, y)]
            return out  # each O3' 1.6 A from the next P
        atoms = nucleotides('A', ['0DC', '0DG', '0DC', '0DG'], 0.0) + nucleotides('B', ['0DC', '0DG'], 50.0)
        text = HEADER + ''.join('HETATM {} X {} {} 0.0 1.00 10.00 {} {} {} "{}" 1\n'.format(i, x, y, n, name, chain, atom)
                                for i, (n, name, chain, atom, x, y) in enumerate(atoms, 1)) + '#\n'
        out = rebuilt(text)
        self.assertEqual(warnings(out), 0)
        self.assertEqual(table(out, '_entity', 'id', 'type'),
                         [('1', 'polymer'), ('2', 'non-polymer'), ('3', 'non-polymer')])
        self.assertEqual(table(out, '_entity_poly_seq', 'num', 'mon_id'),
                         [('1', '0DC'), ('2', '0DG'), ('3', '0DC'), ('4', '0DG')])

    def test_unknown_residues(self):
        """UNK is an amino acid of unknown type: a chain of them is a polypeptide(L), as in the PDB."""
        text = HEADER + ''.join('ATOM {} N 0.0 0.0 0.0 1.00 10.00 {} UNK A N 1\n'.format(n, n)
                                for n in range(1, 5)) + '#\n'
        out = rebuilt(text)
        self.assertEqual(warnings(out), 0)
        poly = rows(out, '_entity_poly')[0]
        self.assertEqual((poly['type'], poly['pdbx_seq_one_letter_code'], poly['pdbx_seq_one_letter_code_can']),
                         ('polypeptide(L)', '(UNK)(UNK)(UNK)(UNK)', 'XXXX'))
        self.assertEqual(dict(table(out, '_chem_comp', 'id', 'type'))['UNK'], 'L-peptide linking')

    def test_no_residue_names(self):
        text = COPIES.replace('_atom_site.auth_comp_id\n', '')
        text = '\n'.join(' '.join(line.split()[:9] + line.split()[10:]) if line.startswith(('ATOM', 'HETATM'))
                         else line for line in text.split('\n'))
        with self.assertRaisesRegex(_cif.CIFError, 'no residue names'):
            rebuilt(text)

    def test_no_atoms(self):
        text = 'data_X\n_entry.id X\n#\n'
        self.assertEqual(rebuilt(text), text)

    def test_label_ids_incomplete(self):
        text = COPIES.replace('_atom_site.auth_seq_id\n', '_atom_site.label_entity_id\n_atom_site.auth_seq_id\n')
        text = text.replace(' 1.00 10.00 ', ' 1.00 10.00 1 ')
        with self.assertRaises(_cif.CIFError):
            rebuilt(text)


@unittest.skipUnless(REAL, SKIP)
class TestRealEntries(unittest.TestCase):
    """Entries cut to their atoms and rebuilt: their molecules come back."""

    def atoms(self, name):
        return run_tool(mmcif_keepcat, read_path(REAL[name]), ['_atom_site'])

    def test_label_ids_kept(self):
        for name in ('4hhb', '1stp', '1ehz'):
            original = read_path(REAL[name])
            out = rebuilt(self.atoms(name))
            self.assertEqual(warnings(out), 0, name)
            for category, columns in (('_entity', ('id', 'type', 'pdbx_number_of_molecules')),
                                      ('_struct_asym', ('id', 'entity_id'))):
                self.assertEqual(sorted(table(out, category, *columns)), sorted(table(original, category, *columns)),
                                 (name, category))
            observed = {r[:3] for r in table(original, '_pdbx_poly_seq_scheme', 'entity_id', 'seq_id', 'mon_id',
                                                   'auth_seq_num') if r[3] != '?'}
            self.assertEqual(set(table(out, '_entity_poly_seq', 'entity_id', 'num', 'mon_id')), observed, name)

    def test_label_ids_assigned(self):
        for name in ('4hhb', '2rh1', '6vxx'):
            original = read_path(REAL[name])
            out = rebuilt(without_labels(self.atoms(name)))
            self.assertEqual(warnings(out), 0, name)
            before = {(r['auth_asym_id'], r['auth_seq_id'], r['pdbx_PDB_ins_code'], r['auth_comp_id']):
                      (r['label_entity_id'], r['label_seq_id']) for r in rows(original)}
            after = {(r['auth_asym_id'], r['auth_seq_id'], r['pdbx_PDB_ins_code'], r['auth_comp_id']):
                     (r['label_entity_id'], r['label_seq_id']) for r in rows(out)}
            numbered = {}  # the original (entity, position) -> the new ones: one per position, in the same order
            for key, (entity, seq) in before.items():
                if seq not in ('.', '?'):
                    numbered.setdefault((entity, int(seq)), set()).add(int(after[key][1]))
            self.assertTrue(all(len(v) == 1 for v in numbered.values()), name)
            for entity in {e for e, _ in numbered}:
                new = [numbered[k].pop() for k in sorted(k for k in numbered if k[0] == entity)]
                self.assertEqual(new, sorted(new), (name, entity))
        polymers = [r for r in table(rebuilt(without_labels(self.atoms('6vxx'))), '_entity', 'id', 'type')
                    if r[1] == 'polymer']
        self.assertEqual(len(polymers), 1)  # the three copies, modelled over different ranges


if __name__ == '__main__':
    unittest.main()
