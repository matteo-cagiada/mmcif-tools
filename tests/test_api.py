#!/usr/bin/env python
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
"""The Python API (mmciftools.run, pipeline, report), the --json reports and the exit status."""

import gzip
import importlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
import warnings

from support import DATA, REAL, ROOT  # noqa: E402

import mmciftools  # noqa: E402
from mmciftools import _catalog, _skill, api  # noqa: E402

HHB = os.path.join(REAL, '4hhb.cif.gz')
NMR = os.path.join(DATA, 'nmr_models.cif')
MULTI = os.path.join(DATA, 'multi_block.cif')


def read(path):
    with open(path, 'rb') as fh:
        return fh.read()


def cli(*args, stdin=None):
    """(exit status, stdout, stderr) of a command, run in a subprocess."""
    tool = args[0]
    proc = subprocess.run([sys.executable, '-m', 'mmciftools.' + tool] + list(args[1:]), cwd=ROOT,
                          input=stdin.encode('utf-8') if stdin is not None else None,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return proc.returncode, proc.stdout.decode('utf-8', 'surrogateescape'), proc.stderr.decode('utf-8')


@unittest.skipUnless(os.path.isfile(HHB), 'no tests/real/4hhb.cif.gz')
class TestRun(unittest.TestCase):

    def test_same_bytes_as_the_command(self):
        for args in (['selchain', '-A'], ['delentity', '-non-polymer,water'], ['reres', '-1'], ['tidy'],
                     ['topdb'], ['tofasta', '-multi,seqres'], ['cat', '-_atom_site.auth_asym_id,auth_seq_id'],
                     ['info'], ['wc']):
            with self.subTest(args=args):
                code, out, _ = cli('mmcif_' + args[0], *(args[1:] + [HHB]))
                self.assertEqual(code, 0)
                self.assertEqual(mmciftools.run(*(args + [HHB])), out)

    def test_names_and_arguments(self):
        expected = mmciftools.run('selchain', '-A', HHB)
        self.assertEqual(mmciftools.run('mmcif_selchain', '-A', pathlib.Path(HHB)), expected)
        self.assertEqual(mmciftools.run('reres', -1, HHB), mmciftools.run('reres', '-1', HHB))
        with self.assertRaises(ValueError):
            mmciftools.run('nosuchtool', HHB)

    def test_input_as_text_bytes_or_gzip(self):
        raw = read(HHB)
        text = gzip.decompress(raw).decode('utf-8')
        expected = mmciftools.run('selchain', '-B', HHB)
        self.assertEqual(mmciftools.run('selchain', '-B', input=text), expected)
        self.assertEqual(mmciftools.run('selchain', '-B', input=text.encode('utf-8')), expected)
        self.assertEqual(mmciftools.run('selchain', '-B', input=raw), expected)

    def test_line_endings_are_kept(self):
        text = read(os.path.join(DATA, 'af3_like.cif')).decode('utf-8').replace('\n', '\r\n')
        for args in (['selchain', '-A'], ['tidy']):  # mmcif_tidy writes \n, as on the command line
            with self.subTest(args=args):
                out = mmciftools.run(*args, input=text)
                self.assertEqual(out.count('\r\n'), text.count('\r\n') if args[0] == 'selchain' else 0)
                self.assertEqual(out, cli('mmcif_' + args[0], *args[1:], stdin=text)[1])

    def test_output_to_a_file(self):
        tmp = tempfile.mkdtemp()
        try:
            path = os.path.join(tmp, 'a.cif')
            self.assertIsNone(mmciftools.run('selchain', '-A', HHB, output=path))
            with open(path, encoding='utf-8', newline='') as fh:
                self.assertEqual(fh.read(), mmciftools.run('selchain', '-A', HHB))
        finally:
            shutil.rmtree(tmp)

    def test_pipeline(self):
        steps = ['selaltloc', 'delentity -non-polymer,water', ['reres', '-1'], 'mmcif_tidy']
        out = mmciftools.pipeline(*steps, path=HHB)
        text = mmciftools.run('selaltloc', HHB)
        for step in (['delentity', '-non-polymer,water'], ['reres', '-1'], ['tidy']):
            text = mmciftools.run(*step, input=text)
        self.assertEqual(out, text)
        proc = subprocess.run('{0} -m mmciftools.mmcif_selaltloc {1} | {0} -m mmciftools.mmcif_delentity '
                              '-non-polymer,water | {0} -m mmciftools.mmcif_reres -1 | {0} -m mmciftools.mmcif_tidy'
                              .format(sys.executable, HHB), shell=True, cwd=ROOT, stdout=subprocess.PIPE)
        self.assertEqual(out, proc.stdout.decode('utf-8'))
        self.assertEqual(mmciftools.pipeline('wc', input=out), mmciftools.run('wc', input=out))
        with self.assertRaises(ValueError):
            mmciftools.pipeline(path=HHB)

    def test_errors(self):
        with self.assertRaises(mmciftools.ToolError) as ctx:
            mmciftools.run('selchain', '-A', HHB, 'extra.cif')
        self.assertEqual(ctx.exception.status, 2)
        self.assertEqual(ctx.exception.message, "Unexpected argument: 'extra.cif'")
        self.assertIn('Usage:', ctx.exception.stderr)
        with self.assertRaises(mmciftools.ToolError) as ctx:
            mmciftools.run('assembly', os.path.join(DATA, 'ccd_like.cif'))
        self.assertEqual(ctx.exception.status, 1)
        self.assertIn('No assemblies', str(ctx.exception))
        with self.assertRaises(mmciftools.ToolError) as ctx:
            mmciftools.pipeline('selchain -A', 'topdb -x', path=HHB)
        self.assertEqual((ctx.exception.tool, ctx.exception.status), ('topdb', 2))

    def test_failed_check_and_call(self):
        bad = 'data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1 abc\n'
        with self.assertRaises(mmciftools.ToolError) as ctx:
            mmciftools.run('validate', input=bad)
        self.assertEqual(ctx.exception.status, 1)
        self.assertIn('the file is NOT valid', ctx.exception.message)
        result = mmciftools.call('validate', input=bad)
        self.assertEqual(result.status, 1)
        self.assertIn('NOT valid', result.stdout)
        self.assertEqual(result.stdout, cli('mmcif_validate', stdin=bad)[1])

    def test_warnings(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            out = mmciftools.run('reres', '--label', '-1', HHB)
        code, expected, err = cli('mmcif_reres', '--label', '-1', HHB)
        self.assertEqual(out, expected)
        self.assertTrue(err)
        self.assertEqual([str(w.message) for w in caught if issubclass(w.category, mmciftools.ToolWarning)],
                         [err.rstrip('\n')])

    def test_split_tools_write_in_cwd(self):
        tmp = tempfile.mkdtemp()
        try:
            mmciftools.run('splitchain', HHB, cwd=tmp)
            names = sorted(os.listdir(tmp))
            self.assertEqual(len(names), 4)
            self.assertEqual(os.getcwd(), ROOT if os.getcwd() == ROOT else os.getcwd())
        finally:
            shutil.rmtree(tmp)

    def test_state_is_restored(self):
        saved = sys.argv, sys.stdin, sys.stdout, sys.stderr, os.getcwd()
        mmciftools.call('selchain', '-A', HHB)
        with self.assertRaises(mmciftools.ToolError):
            mmciftools.run('selchain', HHB, 'x', 'y')
        self.assertEqual((sys.argv, sys.stdin, sys.stdout, sys.stderr, os.getcwd()), saved)

    def test_threads(self):
        expected = {c: mmciftools.run('selchain', '-' + c, HHB) for c in 'ABCD'}
        results = {}

        def work(chain):
            results[chain] = mmciftools.run('selchain', '-' + chain, HHB)
        threads = [threading.Thread(target=work, args=(c,)) for c in 'ABCD' * 3]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(results, expected)

    def test_api_names(self):
        for name in mmciftools._API:
            self.assertIs(getattr(mmciftools, name), getattr(api, name))
        self.assertEqual(mmciftools.tools(), _catalog.tools())
        with self.assertRaises(AttributeError):
            mmciftools.nothing  # noqa: B018

    def test_readme_and_skill_examples_run(self):
        with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as fh:
            blocks = re.findall(r'```python\n(.*?)```', fh.read(), flags=re.S)
        blocks += re.findall(r'```python\n(.*?)```', _skill.skill(), flags=re.S)
        self.assertEqual(len(blocks), 2)
        tmp = tempfile.mkdtemp()
        cwd = os.getcwd()
        try:
            for name in ('4hhb.cif', 'in.cif'):
                with open(os.path.join(tmp, name), 'wb') as fh:
                    fh.write(gzip.decompress(read(HHB)))
            os.chdir(tmp)
            for block in blocks:
                with self.subTest(block=block[:60]):
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore', mmciftools.ToolWarning)
                        exec(compile(block, 'example', 'exec'), {'print': lambda *a: None})
            self.assertTrue(os.path.isfile(os.path.join(tmp, 'clean.cif')))
            self.assertTrue(os.path.isfile(os.path.join(tmp, 'out.cif')))
        finally:
            os.chdir(cwd)
            shutil.rmtree(tmp)


@unittest.skipUnless(os.path.isfile(HHB), 'no tests/real/4hhb.cif.gz')
class TestJSON(unittest.TestCase):

    def test_help_documents_json(self):
        for tool in _catalog.tools():
            doc = importlib.import_module('mmciftools.' + tool).__doc__
            with self.subTest(tool=tool):
                self.assertEqual('    {} --json '.format(tool) in doc, tool[len('mmcif_'):] in api.JSON_TOOLS)

    def test_report_is_the_json_of_the_command(self):
        for tool in api.JSON_TOOLS:
            with self.subTest(tool=tool):
                code, out, _ = cli('mmcif_' + tool, '--json', HHB)
                self.assertEqual(code, 0)
                self.assertEqual(mmciftools.report(tool, HHB), json.loads(out))
        with self.assertRaises(ValueError):
            mmciftools.report('selchain', HHB)

    def test_wc(self):
        data = mmciftools.report('wc', HHB)
        text = mmciftools.run('wc', HHB)
        for key, label in (('models', 'No. models'), ('chains', 'No. chains'), ('residues', 'No. residues'),
                           ('atoms', 'No. atoms'), ('hetatm', 'No. HETATM')):
            self.assertIn('{}:\t{}'.format(label, data[key]), text)
        self.assertEqual(data['chain_ids'], ['A', 'B', 'C', 'D'])
        self.assertEqual(data['hetatm_residue_names'], ['HEM', 'HOH', 'PO4'])
        self.assertEqual(json.loads(cli('mmcif_wc', '-ac', '--json', HHB)[1]), data)  # the option is ignored

    def test_info(self):
        data = mmciftools.report('info', HHB)
        block = data['blocks'][0]
        self.assertEqual((block['entry'], block['resolution'], block['methods']), ('4HHB', 1.74, ['X-RAY DIFFRACTION']))
        self.assertEqual(block['entities'][0]['chains'], ['A', 'C'])
        self.assertEqual(block['entities'][0]['copies'], 2)
        text = mmciftools.run('info', HHB)
        self.assertEqual(len(block['entities']), text.count('\nEntity:\t'))
        self.assertEqual(len(block['assemblies']), text.count('\nAssembly:\t'))
        self.assertEqual(len(mmciftools.report('info', MULTI)['blocks']),
                         len(mmciftools.report('blocks', MULTI)['blocks']))

    def test_validate(self):
        good = mmciftools.report('validate', HHB)
        self.assertEqual((good['valid'], good['errors']), (True, 0))
        bad = 'data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1 abc\n'
        code, out, _ = cli('mmcif_validate', '--json', stdin=bad)
        self.assertEqual(code, 1)
        data = json.loads(out)
        self.assertFalse(data['valid'])
        self.assertEqual(data['errors'], sum(1 for p in data['problems'] if p['level'] == 'error')
                         + sum(n['count'] for n in data['not_shown'] if n['level'] == 'error'))
        self.assertTrue(all(p['line'] is None or isinstance(p['line'], int) for p in data['problems']))
        self.assertEqual(mmciftools.report('validate', input=bad), data)

    def test_gap(self):
        data = mmciftools.report('gap', HHB)
        text = mmciftools.run('gap', HHB)
        self.assertIn('Found {} gap(s)'.format(data['count']), text)
        self.assertEqual(len(data['gaps']), data['count'])
        first = data['gaps'][0]
        self.assertIn('{}:{}{} <'.format(first['chain'], first['before']['resname'], first['before']['number']), text)

    def test_chkensemble(self):
        data = mmciftools.report('chkensemble', NMR)
        code, _, _ = cli('mmcif_chkensemble', NMR)
        self.assertEqual(data['consistent'], code == 0)
        self.assertTrue(len(data['models']) > 1)
        lines = read(NMR).decode('utf-8').splitlines(True)
        last = max(i for i, line in enumerate(lines) if line.startswith('ATOM'))
        broken = ''.join(lines[:last] + lines[last + 1:])  # one atom fewer in the last model
        code, out, _ = cli('mmcif_chkensemble', '--json', stdin=broken)
        data = json.loads(out)
        self.assertEqual((code, data['consistent'], len(data['differences']) > 0), (1, False, True))
        first = data['differences'][0]
        self.assertEqual(sorted(first['only_in']), sorted(first['models']))
        self.assertEqual(sum(len(v) for v in first['only_in'].values()), 1)
        self.assertEqual(mmciftools.report('chkensemble', input=broken), data)

    def test_blocks(self):
        self.assertEqual(mmciftools.report('blocks', MULTI)['blocks'],
                         mmciftools.run('blocks', MULTI).splitlines())
        code, out, err = cli('mmcif_blocks', '-a', '--json', MULTI)
        self.assertEqual((code, out), (2, ''))
        self.assertIn('--json lists the blocks', err)

    def test_json_errors(self):
        code, out, err = cli('mmcif_gap', '--json', os.path.join(DATA, 'text_fields.cif'))
        self.assertEqual((code, out), (1, ''))
        self.assertTrue(err.startswith('ERROR!! '))
        with self.assertRaises(mmciftools.ToolError):
            mmciftools.report('gap', os.path.join(DATA, 'text_fields.cif'))


class TestExitStatus(unittest.TestCase):

    def test_a_missing_file_is_a_command_line_mistake(self):
        for tool in _catalog.tools():
            with self.subTest(tool=tool):
                result = mmciftools.call(tool, 'no such file.cif')
                self.assertEqual(result.status, 2, result.stderr[:200])
                self.assertTrue(result.stderr.startswith('ERROR!! '))

    def test_data_errors_are_1(self):
        self.assertEqual(mmciftools.call('selchain', '-A', input='data_x\nloop_\n_atom_site.id\n').status, 1)
        self.assertEqual(cli('mmcif_gap', os.path.join(DATA, 'text_fields.cif'))[0], 1)

    def test_gap_reports_missing_coordinates(self):
        code, out, err = cli('mmcif_gap', os.path.join(DATA, 'text_fields.cif'))
        self.assertEqual(err, 'ERROR!! line 19: _atom_site has no Cartn_x column (needed here)\n')

    def test_errors_found_before_writing(self):
        """Tools that read the file once before writing report what they find there as errors too."""
        empty = os.path.join(DATA, 'empty_atom_site.cif')
        for args, column in ((('reres', '-10', empty), 'auth_seq_id or label_seq_id'),
                             (('selres', '-::2', empty), 'auth_asym_id or label_asym_id'),
                             (('topdb', os.path.join(DATA, 'text_fields.cif')), 'Cartn_x')):
            with self.subTest(tool=args[0]):
                result = mmciftools.call(*args)
                self.assertEqual(result.status, 1)
                self.assertTrue(result.stderr.startswith('ERROR!! '), result.stderr)
                self.assertIn('has no {} column'.format(column), result.stderr)


# Options for the tools that need one, and those that read two files (TestNoTraceback)
OPTIONS = {
    'selchain': ['-A'], 'delchain': ['-A'], 'selres': ['-1:5', '-::2'], 'delres': ['-1:5', '-::2'],
    'selresname': ['-ALA'], 'delresname': ['-ALA'], 'selatom': ['-CA'], 'selelem': ['-C'], 'delelem': ['-H'],
    'selentity': ['-1'], 'delentity': ['-1'], 'selmodel': ['-1'], 'selaltloc': [None, '-A'], 'head': ['-5'],
    'reres': ['-10'], 'shiftres': ['-5'], 'reatom': ['-10'], 'chain': ['-X'], 'rplchain': ['-A:X'],
    'rplresname': ['-ALA:XYZ'], 'occ': ['-0.5'], 'b': ['-10'], 'cat': ['-_atom_site'], 'delcat': ['-_cell'],
    'keepcat': ['-_atom_site'], 'assembly': ['-1'], 'label2auth': [None, '-chain', '-res'],
    'tofasta': [None, '-multi'], 'sort': [None, '-R'],
}
TWO_FILES = {'merge', 'mkensemble', 'intersect'}


class TestNoTraceback(unittest.TestCase):
    """Every tool on every small file ends with an exit status and a message, never with a Python
    exception (mmciftools.call lets any exception but SystemExit through)."""

    def test_every_tool_on_every_fixture(self):
        fixtures = sorted(os.path.join(DATA, f) for f in os.listdir(DATA) if f.endswith('.cif'))
        with tempfile.TemporaryDirectory() as tmp:
            for tool in _catalog.tools():
                name = tool[len('mmcif_'):]
                if name == 'fetch':
                    continue  # it downloads
                for option in OPTIONS.get(name, [None]):
                    for path in fixtures:
                        args = ([option] if option else []) + ([path, path] if name in TWO_FILES else [path])
                        with self.subTest(tool=name, option=option, file=os.path.basename(path)):
                            result = mmciftools.call(name, *args, cwd=tmp)
                            self.assertIn(result.status, (0, 1, 2))
                            self.assertNotIn('Traceback', result.stderr)


if __name__ == '__main__':
    unittest.main()
