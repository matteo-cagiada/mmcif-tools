# -*- coding: utf-8 -*-
#
# Copyright 2026 the mmcif-tools authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unit tests: rows of _atom_site_anisotrop follow the atoms of their own data
block, whatever the order of the tables.

mmCIF does not fix the order of the tables (the wwPDB writes _atom_site
first), and a file may hold several data blocks, whose atom ids may repeat.
Every tool that removes, renames or renumbers atoms is run on the same
structure with _atom_site_anisotrop after and before _atom_site, and in one
and in two data blocks.
"""

import unittest

from support import reference_problems, rows, run_tool, split_files  # noqa: E402

from mmciftools import (  # noqa: E402
    _atoms, _cif, mmcif_delchain, mmcif_delhetatm, mmcif_delres, mmcif_fixinsert, mmcif_head,
    mmcif_reatom, mmcif_reres, mmcif_selaltloc, mmcif_selatom, mmcif_selchain, mmcif_selres, mmcif_sort,
    mmcif_uniqname)

ATOM_HEADER = '''loop_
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
'''

ANISO_HEADER = '''loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.type_symbol
_atom_site_anisotrop.pdbx_label_atom_id
_atom_site_anisotrop.pdbx_label_alt_id
_atom_site_anisotrop.pdbx_label_comp_id
_atom_site_anisotrop.pdbx_label_asym_id
_atom_site_anisotrop.pdbx_label_seq_id
_atom_site_anisotrop.U[1][1]
_atom_site_anisotrop.pdbx_auth_seq_id
_atom_site_anisotrop.pdbx_PDB_ins_code
_atom_site_anisotrop.pdbx_auth_comp_id
_atom_site_anisotrop.pdbx_auth_asym_id
_atom_site_anisotrop.pdbx_auth_atom_id
'''

# (group, chain, number, insertion code, residue, atoms); an atom 'CA:A' is CA at alternate location A
FIRST = [('ATOM', 'B', 1, '?', 'ALA', ['N', 'CA']),
         ('ATOM', 'B', 2, '?', 'GLY', ['N', 'CA:A', 'CA:B']),
         ('ATOM', 'A', 1, '?', 'ALA', ['N', 'CA']),
         ('ATOM', 'A', 1, 'A', 'SER', ['N', 'CA']),
         ('HETATM', 'A', 101, '?', 'LIG', ['CL', 'CL', 'C1'])]
# Other chains and residues under the same atom ids
SECOND = [('HETATM', 'C', 201, '?', 'LIG', ['CL', 'CL']),
          ('ATOM', 'A', 5, '?', 'SER', ['N', 'CA', 'OG']),
          ('ATOM', 'A', 5, 'B', 'THR', ['N', 'CA']),
          ('ATOM', 'B', 7, '?', 'THR', ['N', 'CA:A', 'CA:B'])]


def block(name, layout, aniso_first=False):
    """The text of a data block with these atoms, each with an anisotropic row."""
    atoms, aniso, n = [], [], 0
    for group, chain, number, icode, residue, names in layout:
        seq = '.' if group == 'HETATM' else str(number)
        for atom in names:
            n += 1
            atom, _, alt = atom.partition(':')
            alt = alt or '.'
            occupancy = {'A': '0.60', 'B': '0.40'}.get(alt, '1.00')
            element = 'CL' if atom.startswith('CL') else atom[0]
            atoms.append('{} {} {} {} {} {} {} 1 {} {} {}.0 0.0 0.0 {} 10.0 {} {} {} {} 1\n'.format(
                group, n, element, atom, alt, residue, chain, seq, icode, n, occupancy, number, residue,
                chain, atom))
            aniso.append('{} {} {} {} {} {} {} 0.{:04d} {} {} {} {} {}\n'.format(
                n, element, atom, alt, residue, chain, seq, n, number, icode, residue, chain, atom))
    atoms = ATOM_HEADER + ''.join(atoms) + '#\n'
    aniso = ANISO_HEADER + ''.join(aniso) + '#\n'
    return 'data_{}\n'.format(name) + (aniso + atoms if aniso_first else atoms + aniso)


def aniso_first(text):
    """The same file with _atom_site_anisotrop moved before _atom_site in each data block."""
    out = []
    for part in text.split('data_')[1:]:
        start = part.find('loop_\n_atom_site_anisotrop.')
        atoms = part.find('loop_\n_atom_site.')
        if 0 <= atoms < start:
            end = part.index('#\n', start) + 2
            part = part[:atoms] + part[start:end] + part[atoms:start] + part[end:]
        out.append('data_' + part)
    return ''.join(out)


ONE = block('one', FIRST)
TWO = block('two', SECOND)

# Tools that work on each data block on its own, with the arguments of their run()
LOCAL = [
    (mmcif_selchain, (['A'],)),
    (mmcif_delchain, (['A'],)),
    (mmcif_delchain, (['B'],)),
    (mmcif_selres, ({1}, [])),
    (mmcif_delres, ((1, 2, 1),)),
    (mmcif_delres, ((float('-inf'), float('inf'), 2),)),
    (mmcif_selatom, ({'CA'},)),
    (mmcif_delhetatm, ()),
    (mmcif_selaltloc, ()),
    (mmcif_selaltloc, ('B',)),
    (mmcif_fixinsert, ()),
    (mmcif_uniqname, ()),
    (mmcif_sort, ('CR',)),
]
# Tools whose count or numbering runs on over the blocks
ACROSS = [
    (mmcif_head, (5,)),
    (mmcif_reatom, (100,)),
    (mmcif_reres, (10,)),
]


def aniso_rows(text):
    """(id, atom name, alternate location, author chain, author number) of each anisotropic row."""
    return [(r['id'], r['pdbx_auth_atom_id'], r['pdbx_label_alt_id'], r['pdbx_auth_asym_id'],
             r['pdbx_auth_seq_id']) for r in rows(text, '_atom_site_anisotrop')]


class TestTableOrder(unittest.TestCase):
    """_atom_site_anisotrop before _atom_site: the same output, with the tables in their places."""

    def test_the_test_files(self):
        self.assertEqual(aniso_first(ONE), block('one', FIRST, aniso_first=True))
        self.assertEqual(reference_problems(ONE + TWO), set())
        self.assertEqual(reference_problems(aniso_first(ONE + TWO)), set())

    def test_each_tool(self):
        for module, args in LOCAL + ACROSS:
            for text in (ONE, ONE + TWO):
                with self.subTest(tool=module.__name__, args=args, blocks=text.count('data_')):
                    expected = aniso_first(run_tool(module, text, *args))
                    out = run_tool(module, aniso_first(text), *args)
                    self.assertEqual(out, expected)
                    self.assertEqual(reference_problems(out), set())

    def test_rows_are_edited(self):
        """The tests above compare like with like: check that the rows did change."""
        out = run_tool(mmcif_delchain, aniso_first(ONE), ['A'])
        self.assertEqual([r[0] for r in aniso_rows(out)], ['1', '2', '3', '4', '5'])
        out = run_tool(mmcif_reatom, aniso_first(ONE), 100)
        self.assertEqual([r[0] for r in aniso_rows(out)], [str(n) for n in range(100, 112)])
        out = run_tool(mmcif_uniqname, aniso_first(ONE))
        self.assertEqual([r[1] for r in aniso_rows(out)][-3:], ['CL1', 'CL2', 'C1'])
        out = run_tool(mmcif_selaltloc, aniso_first(ONE))
        self.assertEqual([r[:3] for r in aniso_rows(out)][3:5], [('4', 'CA', '.'), ('6', 'N', '.')])
        out = run_tool(mmcif_fixinsert, aniso_first(ONE))  # A 1 and A 1A become A 1 and A 2
        self.assertEqual([r[4] for r in aniso_rows(out)][5:9], ['1', '1', '2', '2'])
        out = run_tool(mmcif_sort, aniso_first(ONE), 'CR')  # chain A, chain B, then HETATM
        self.assertEqual([r[3] for r in aniso_rows(out)], ['A'] * 4 + ['B'] * 5 + ['A'] * 3)

    def test_splitchain(self):
        for text in (ONE, ONE + TWO):
            normal = split_files(text)
            with self.subTest(blocks=text.count('data_')):
                self.assertEqual(split_files(aniso_first(text)),
                                 {chain: aniso_first(out) for chain, out in normal.items()})
                for out in normal.values():
                    self.assertEqual(reference_problems(out), set())

    def test_block_without_atoms(self):
        """Anisotropic rows of a block with no _atom_site are kept as they are."""
        lone = 'data_lone\n' + TWO[TWO.index('loop_\n_atom_site_anisotrop.'):]
        out = run_tool(mmcif_delchain, aniso_first(ONE) + lone, ['A'])
        self.assertTrue(out.endswith(lone))


class TestBlocks(unittest.TestCase):
    """Atom ids repeat across data blocks: each block's rows follow its own atoms."""

    def test_each_block_on_its_own(self):
        for module, args in LOCAL:
            with self.subTest(tool=module.__name__, args=args):
                self.assertEqual(run_tool(module, ONE + TWO, *args),
                                 run_tool(module, ONE, *args) + run_tool(module, TWO, *args))

    def test_rows_of_kept_atoms_stay(self):
        """Atoms 1-5 of the first block go; atoms 1-7 of the second stay, with their rows."""
        out = run_tool(mmcif_delchain, ONE + TWO, ['B'])
        second = out[out.index('data_two'):]
        self.assertEqual([r[0] for r in aniso_rows(second)], [str(n) for n in range(1, 8)])

    def test_renumbering_runs_on(self):
        out = run_tool(mmcif_reatom, aniso_first(ONE + TWO), 1)
        second = out[out.index('data_two'):]
        self.assertEqual([r[0] for r in aniso_rows(second)], [str(n) for n in range(13, 23)])
        self.assertEqual(reference_problems(out), set())


class TestChecks(unittest.TestCase):
    """mmcif_validate compares each row with the atoms of its own block."""

    def test_valid_files(self):
        for text in (ONE, aniso_first(ONE), ONE + TWO, aniso_first(ONE + TWO)):
            self.assertEqual(reference_problems(text), set())

    def test_problems_found(self):
        orphan = TWO.replace('\n10 C CA B THR B 7', '\n99 C CA B THR B 7')
        self.assertEqual(reference_problems(aniso_first(ONE + orphan)),
                         {'_atom_site_anisotrop 99: no atom with this id'})
        moved = TWO.replace('\n1 CL CL . LIG C . 0.0001 201', '\n1 CL CL . LIG C . 0.0001 202')
        self.assertEqual(reference_problems(aniso_first(ONE + moved)),
                         {'_atom_site_anisotrop 1: pdbx_auth_seq_id is 202 but the atom has 201'})


class TestAtomsFirst(unittest.TestCase):
    """_atoms.atoms_first: held events keep their order."""

    def test_order_kept(self):
        for text in (ONE + TWO, aniso_first(ONE + TWO)):
            events = list(_cif.parse(iter(text.splitlines(True)), (_atoms.ATOM_SITE, _atoms.ANISOTROP)))
            aniso = [type(ev) is _cif.Row and ev.loop.category == _atoms.ANISOTROP for ev in events]
            kept = [_atoms.Later(lambda ev: (ev,), ev) if a else ev for ev, a in zip(events, aniso)]
            self.assertEqual(list(_atoms.atoms_first(kept)), events)
            dropped = [_atoms.Later(lambda: ()) if a else ev for ev, a in zip(events, aniso)]
            self.assertEqual(list(_atoms.atoms_first(dropped)), [ev for ev, a in zip(events, aniso) if not a])


if __name__ == '__main__':
    unittest.main()
