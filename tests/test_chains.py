"""
Rows kept and removed by each tool, and tools run one after another (PLAN.md §16, "Wrongly removed rows and
chained tools").

- TestKeptRows: every tool that removes atoms, on the real entries under 500 kB: no row of the other tables is
  removed without a reason, and none is kept with one (kept_rows.py).
- TestChains: results known in advance: two removals in either order, a rename and a removal in either order, a
  selection narrowed twice and at once, a removal run twice, a rename and its inverse; and pipelines, which leave
  no stale row and remove no row without a reason.
- TestPipes: shell pipelines of the commands (gzip input, stdin to stdout) give the same bytes as the tools run in
  Python one after another.

Skipped unless the real entries have been fetched with `python tests/fetch_real.py`.
"""

import collections
import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import kept_rows
from support import ROOT, read_path, real_entries, run_tool
from test_real import INF, calls_for

from mmciftools import (  # noqa: E402
    _atoms, _cif, _refs, mmcif_delchain, mmcif_delelem, mmcif_delhetatm, mmcif_delres, mmcif_delresname, mmcif_head,
    mmcif_intersect, mmcif_label2auth, mmcif_reres, mmcif_rplchain, mmcif_rplresname, mmcif_selaltloc, mmcif_selatom,
    mmcif_selchain, mmcif_selentity, mmcif_selhetatm, mmcif_selmodel, mmcif_selres, mmcif_shiftres, mmcif_splitchain,
    mmcif_splitmodel, mmcif_tidy)

SMALL = [p for p in real_entries() if os.path.getsize(p) < 500000]
SKIP = 'real entries not fetched (run: python tests/fetch_real.py)'
REMOVERS = ('mmcif_selchain', 'mmcif_delchain', 'mmcif_selres range', 'mmcif_selres step', 'mmcif_delres range',
            'mmcif_delres step', 'mmcif_selresname', 'mmcif_delresname', 'mmcif_selatom', 'mmcif_selelem',
            'mmcif_selhetatm', 'mmcif_delhetatm', 'mmcif_selaltloc', 'mmcif_selaltloc A', 'mmcif_selmodel',
            'mmcif_delelem', 'mmcif_head', 'mmcif_selentity', 'mmcif_delentity')


def name(path):
    return os.path.basename(path).split('.')[0]


def atoms_of(text):
    return [r.as_dict() for r in kept_rows.events(text, ('_atom_site',)) if type(r) is _cif.Row]


def split(module, text):
    tmp = tempfile.mkdtemp()
    try:
        return [read_path(p) for p in module.run(io.StringIO(text, newline=''), 'x', None, outdir=tmp)]
    finally:
        shutil.rmtree(tmp)


def intersect(text, other):
    tmp = tempfile.mkdtemp()
    try:
        paths = [os.path.join(tmp, f) for f in ('a.cif', 'b.cif')]
        for path, t in zip(paths, (text, other)):
            with open(path, 'w', encoding='utf-8', errors='surrogateescape', newline='') as fh:
                fh.write(t)
        out = io.StringIO()
        _cif.write(mmcif_intersect.run(paths), out)
        return out.getvalue()
    finally:
        shutil.rmtree(tmp)


def removals(text):
    """[(label, function of text -> [output texts])] of the tools that remove atoms."""
    atoms = atoms_of(text)
    chains = list(dict.fromkeys(a['auth_asym_id'] for a in atoms))
    labels = list(dict.fromkeys(a['label_asym_id'] for a in atoms))
    out = [(label, (lambda t, m=module, a=args: [run_tool(m, t, *a)]))
           for label, module, args in calls_for(atoms) if label in REMOVERS]
    return out + [
        ('mmcif_selchain --label', lambda t: [run_tool(mmcif_selchain, t, [labels[0]], scheme='label')]),
        ('mmcif_delelem H', lambda t: [run_tool(mmcif_delelem, t, ['H'])]),
        ('mmcif_splitchain', lambda t: split(mmcif_splitchain, t)),
        ('mmcif_splitmodel', lambda t: split(mmcif_splitmodel, t)),
        ('mmcif_intersect', lambda t: [intersect(t, run_tool(mmcif_selchain, text, chains[-1:]))]),
    ]


@unittest.skipUnless(SMALL, SKIP)
class TestKeptRows(unittest.TestCase):

    def test_no_row_removed_without_a_reason(self):
        for path in SMALL:
            text = read_path(path)
            tagged = kept_rows.tag(text)
            for label, call in removals(text):
                with self.subTest(entry=name(path), tool=label):
                    try:
                        plain = call(text)
                    except _cif.CIFError:
                        continue  # a refusal (tested in test_real)
                    outs = call(tagged[0])
                    self.assertEqual([kept_rows.tables(kept_rows.strip(o)) for o in outs],
                                     [kept_rows.tables(p) for p in plain], 'the tags changed the output')
                    self.assertEqual(kept_rows.check(tagged, outs)[:3], [])

    def test_a_row_removed_by_mistake_is_seen(self):
        """The check itself: a kept row deleted by hand, and a removed row put back."""
        text = read_path(next(p for p in SMALL if name(p) == '4hhb'))
        tagged = kept_rows.tag(text)
        out = run_tool(mmcif_selchain, tagged[0], ['A']).split('\n')
        helix = next(i for i, line in enumerate(out) if line.startswith('HELX_P HELX_P1 '))
        found = kept_rows.check(tagged, ['\n'.join(out[:helix] + out[helix + 1:])])
        self.assertEqual([(k, c) for k, c, *_ in found], [('removed without reason', '_struct_conf')])
        stale = next(line for line in tagged[0].split('\n') if line.startswith('HELX_P') and ' B ' in line)
        found = kept_rows.check(tagged, ['\n'.join(out[:helix] + [stale] + out[helix:])])
        self.assertEqual([(k, c) for k, c, *_ in found], [('kept with reason', '_struct_conf')])


def T(module, *args, scheme=None):
    """A step of a chain: (label, function of text)."""
    label = ' '.join([module.__name__.split('_', 1)[1]] + [repr(a) for a in args])
    return label, (lambda text: run_tool(module, text, *args, scheme=scheme))


def run(steps, text):
    for _, f in steps:
        text = f(text)
    return text


def cases(text):
    """[(kind, steps, other steps or None for a pipeline)]."""
    atoms = atoms_of(text)
    chains = list(dict.fromkeys(a['auth_asym_id'] for a in atoms))
    numbers = sorted({n for n in (_atoms.as_int(a['auth_seq_id']) for a in atoms) if n is not None})
    names = {a['label_comp_id'] for a in atoms}
    c0, c1 = chains[0], chains[1] if len(chains) > 1 else chains[0]
    first = numbers[0]
    r1, r2 = (first, first + 10, 1), (first + 5, first + 20, 1)
    # (not the steps: "every 4th residue" counts the residues of the file it is given)
    rm = [T(mmcif_selchain, [c0]), T(mmcif_delchain, [c0]), T(mmcif_delres, r1), T(mmcif_selres, set(), [r2]),
          T(mmcif_delresname, ['HOH']), T(mmcif_selatom, ['CA', 'P']), T(mmcif_delhetatm), T(mmcif_selhetatm),
          T(mmcif_selaltloc, 'A'), T(mmcif_selaltloc, None), T(mmcif_selmodel, [1]), T(mmcif_delelem, ['H']),
          T(mmcif_selentity, set(), {'polymer'})]
    pairs = [(0, 2), (0, 3), (0, 4), (2, 8), (2, 3), (10, 11), (1, 5), (3, 6), (12, 2), (3, 9), (4, 8), (6, 11),
             (7, 4), (5, 9), (1, 12)]
    out = [('commute', [rm[i], rm[j]], [rm[j], rm[i]]) for i, j in pairs]
    out += [
        ('commute', [T(mmcif_shiftres, 10), T(mmcif_selchain, [c0])], [T(mmcif_selchain, [c0]), T(mmcif_shiftres, 10)]),
        ('commute', [T(mmcif_shiftres, 10), T(mmcif_delres, (r1[0] + 10, r1[1] + 10, 1))],
         [T(mmcif_delres, r1), T(mmcif_shiftres, 10)]),
        ('commute', [T(mmcif_label2auth, True, True), T(mmcif_delhetatm)],
         [T(mmcif_delhetatm), T(mmcif_label2auth, True, True)]),
        ('commute', [T(mmcif_selaltloc, 'A'), T(mmcif_shiftres, 10)], [T(mmcif_shiftres, 10), T(mmcif_selaltloc, 'A')]),
        ('compose', [T(mmcif_selchain, [c0, c1]), T(mmcif_selchain, [c0])], [T(mmcif_selchain, [c0])]),
        ('compose', [T(mmcif_head, 1000), T(mmcif_head, 300)], [T(mmcif_head, 300)]),
        ('compose', [T(mmcif_selres, set(), [(first, first + 30, 1)]), T(mmcif_selres, set(), [(first + 10, first + 60, 1)])],
         [T(mmcif_selres, set(), [(first + 10, first + 30, 1)])]),
        ('compose', [T(mmcif_delres, (first, first + 5, 1)), T(mmcif_delres, (first + 6, first + 12, 1))],
         [T(mmcif_delres, (first, first + 12, 1))]),
        ('back', [T(mmcif_rplchain, (c0, 'ZZ')), T(mmcif_rplchain, ('ZZ', c0))], []),
        ('back', [T(mmcif_shiftres, 7), T(mmcif_shiftres, -7)], []),
        ('back', [T(mmcif_shiftres, -1000), T(mmcif_shiftres, 1000)], []),
    ]
    out += [('twice', [step, step], [step]) for step in rm]
    if 'HOH' in names and 'WAT' not in names:
        out += [('commute', [T(mmcif_rplresname, ('HOH', 'WAT')), T(mmcif_selchain, [c0])],
                 [T(mmcif_selchain, [c0]), T(mmcif_rplresname, ('HOH', 'WAT'))]),
                ('back', [T(mmcif_rplresname, ('HOH', 'WAT')), T(mmcif_rplresname, ('WAT', 'HOH'))], [])]
    # Not here, as expected: selaltloc A | selaltloc keeps fewer atoms than selaltloc A (an atom with no conformer
    # A keeps the others, and the second run picks one; as in 0.1); rplchain A:ZZ | delchain ZZ leaves ZZ, not A,
    # in _pdbx_branch_scheme.auth_asym_id (the depositor's chain of a sugar, which the rename renames).
    out += [
        ('pipeline', [T(mmcif_selmodel, [1]), T(mmcif_selaltloc, None), T(mmcif_delhetatm), T(mmcif_selchain, [c0])], None),
        ('pipeline', [T(mmcif_delelem, ['H']), T(mmcif_selaltloc, 'A'), T(mmcif_delresname, ['HOH']),
                      T(mmcif_delres, r1), T(mmcif_selchain, [c0, c1])], None),
        ('pipeline', [T(mmcif_selchain, [c0]), T(mmcif_delres, (-INF, INF, 3)), T(mmcif_selatom, ['CA', 'P'])], None),
        ('pipeline', [T(mmcif_selentity, set(), {'polymer'}), T(mmcif_head, 2000), T(mmcif_delchain, [c1])], None),
        ('pipeline', [T(mmcif_selmodel, [1]), T(mmcif_reres, 1), T(mmcif_rplchain, (c0, 'X')),
                      T(mmcif_shiftres, 100), T(mmcif_selchain, ['X'])], None),
        ('pipeline', [T(mmcif_label2auth, True, True), T(mmcif_delresname, ['HOH']), T(mmcif_shiftres, -1000)], None),
    ]
    return out


@unittest.skipUnless(SMALL, SKIP)
class TestChains(unittest.TestCase):

    def test_known_results(self):
        for path in SMALL:
            text = read_path(path)
            before, tagged = _refs.look(kept_rows.source(text)), None
            base = collections.Counter((c, k) for c, k, m in _refs.problems(kept_rows.source(text)))  # the input's
            for kind, steps, other in cases(text):
                label = ' | '.join(lbl for lbl, _ in steps)
                with self.subTest(entry=name(path), kind=kind, steps=label):
                    try:
                        got = run(steps, text)
                        want = run(other, text) if other is not None else None
                    except _cif.CIFError:
                        continue  # a refusal
                    if other is not None:
                        self.assertEqual(kept_rows.tables(got), kept_rows.tables(want))
                        continue
                    renames = any(lbl.split()[0] in ('reres', 'rplchain', 'shiftres', 'label2auth') for lbl, _ in steps)
                    found = _refs.problems(kept_rows.source(got), None if renames else before)
                    extra = collections.Counter((c, k) for c, k, m in found) - base
                    self.assertEqual([m for c, k, m in found if (c, k) in extra][:3], [])
                    if not renames:
                        tagged = tagged or kept_rows.tag(text)
                        self.assertEqual(kept_rows.check(tagged, [run(steps, tagged[0])])[:3], [])


@unittest.skipUnless(SMALL, SKIP)
class TestPipes(unittest.TestCase):

    def test_shell_pipelines(self):
        env = dict(os.environ, PYTHONPATH=ROOT)

        def cmd(tool, *opts):
            return [sys.executable, '-m', 'mmciftools.mmcif_' + tool] + list(opts)

        for path in [p for p in SMALL if name(p) in ('4hhb', '1d3z', '2rh1')]:
            text = read_path(path)
            atoms = atoms_of(text)
            c0, first = atoms[0]['auth_asym_id'], min(n for n in (_atoms.as_int(a['auth_seq_id']) for a in atoms)
                                                      if n is not None)
            for commands, steps in [
                    ([cmd('selmodel', '-1'), cmd('selaltloc'), cmd('delhetatm'), cmd('selchain', '-' + c0)],
                     [T(mmcif_selmodel, [1]), T(mmcif_selaltloc, None), T(mmcif_delhetatm), T(mmcif_selchain, [c0])]),
                    ([cmd('delelem', '-H'), cmd('selaltloc', '-A'), cmd('delres', '-{}:{}'.format(first, first + 10)),
                      cmd('shiftres', '-10'), cmd('tidy')],
                     [T(mmcif_delelem, ['H']), T(mmcif_selaltloc, 'A'), T(mmcif_delres, (first, first + 10, 1)),
                      T(mmcif_shiftres, 10), T(mmcif_tidy)]),
                    ([cmd('rplchain', '-{}:ZZ'.format(c0)), cmd('selatom', '-CA,P'), cmd('selchain', '-ZZ')],
                     [T(mmcif_rplchain, (c0, 'ZZ')), T(mmcif_selatom, ['CA', 'P']), T(mmcif_selchain, ['ZZ'])])]:
                with self.subTest(entry=name(path), commands=' | '.join(c[2] for c in commands)):
                    procs, prev = [], None
                    for i, c in enumerate(commands):  # the first command reads the .gz file, the others stdin
                        p = subprocess.Popen(c + [path] if i == 0 else c, stdin=prev, stdout=subprocess.PIPE,
                                             stderr=subprocess.DEVNULL, env=env)
                        if prev is not None:
                            prev.close()
                        prev = p.stdout
                        procs.append(p)
                    out = procs[-1].stdout.read()
                    procs[-1].stdout.close()
                    self.assertEqual([p.wait() for p in procs], [0] * len(procs))
                    self.assertEqual(out, run(steps, text).encode('utf-8', 'surrogateescape'))


if __name__ == '__main__':
    unittest.main()
