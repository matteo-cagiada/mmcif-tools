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
"""The mmcif-tools command (python -m mmciftools), its citation and the skill for AI agents."""

import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

from support import REAL, ROOT  # noqa: E402

from mmciftools import __version__, _catalog, _skill  # noqa: E402


def run(*args):
    proc = subprocess.run([sys.executable, '-m', 'mmciftools'] + list(args), stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, cwd=ROOT)
    return proc.returncode, proc.stdout.decode('utf-8'), proc.stderr.decode('utf-8')


def console_scripts():
    with open(os.path.join(ROOT, 'pyproject.toml'), encoding='utf-8') as fh:
        table = fh.read().split('[project.scripts]', 1)[1].split('\n[', 1)[0]
    return re.findall(r'^(mmcif_\w+)\s*=', table, flags=re.M)


class TestMain(unittest.TestCase):

    def test_lists_every_tool_by_group(self):
        code, out, err = run()
        self.assertEqual((code, err), (0, ''))
        self.assertIn('mmcif-tools {}: 54 tools.'.format(__version__), out)
        self.assertEqual(sorted(_catalog.tools()), sorted(console_scripts()))
        for tool in console_scripts():
            self.assertRegex(out, r'\n  {} +\S'.format(tool))
        for group, _ in _catalog.GROUPS:
            self.assertIn('\n{}\n'.format(group), out)

    def test_version_and_help(self):
        self.assertEqual(run('--version'), (0, 'mmcif-tools {}\n'.format(__version__), ''))
        code, out, _ = run('--help')
        self.assertEqual(code, 0)
        self.assertIn('Usage:', out)

    def test_wrong_arguments_fail(self):
        for args in (['bogus'], ['skill', '--other'], ['-A'], ['cite', 'x']):
            with self.subTest(args=args):
                code, out, err = run(*args)
                self.assertEqual((code, out), (2, ''))  # a mistake on the command line
                self.assertTrue(err.startswith('ERROR!! '))

    def test_cite(self):
        code, out, _ = run('cite')
        self.assertEqual(code, 0)
        self.assertIn('version {}. Zenodo. https://doi.org/{}'.format(__version__, _catalog.DOI), out)
        self.assertIn('  version   = {{{}}},\n'.format(__version__), out)
        with open(os.path.join(ROOT, 'CITATION.cff'), encoding='utf-8') as fh:
            self.assertIn('doi: {}\n'.format(_catalog.DOI), fh.read())

    def test_reference_has_every_help_text(self):
        code, out, _ = run('reference')
        self.assertEqual(code, 0)
        for tool in console_scripts():
            self.assertIn('\n## {}\n\n{}\n'.format(tool, _catalog.doc(tool).rstrip()), out)

    def test_skill(self):
        code, out, _ = run('skill')
        self.assertEqual(code, 0)
        self.assertTrue(out.startswith('---\nname: mmcif-tools\ndescription: '))
        self.assertEqual(out, _skill.skill())
        code, body, _ = run('skill', '--body')
        self.assertEqual(code, 0)
        self.assertTrue(body.startswith('# mmcif-tools\n'))
        self.assertTrue(out.endswith(body))
        self.assertIn('Written for mmcif-tools {};'.format(__version__), body)
        self.assertNotIn('@VERSION@', out)

    def test_skill_names_only_real_tools(self):
        named = set(re.findall(r'\bmmcif_[a-z0-9]+', _skill.skill()))
        self.assertEqual(sorted(named - set(console_scripts())), [])

    @unittest.skipUnless(os.path.isfile(os.path.join(REAL, '4hhb.cif.gz')), 'no tests/real/4hhb.cif.gz')
    def test_skill_recipes_run(self):
        """Every command of the skill's code blocks runs on 4HHB (but mmcif_fetch, which downloads)."""
        commands = []
        for block in re.findall(r'```bash\n(.*?)```', _skill.skill(), flags=re.S):
            for line in block.splitlines():
                line = line.split('  #', 1)[0].strip()
                if line and not line.startswith('mmcif_fetch'):
                    commands.append(line)
        self.assertGreater(len(commands), 10)
        tmp = tempfile.mkdtemp()
        try:
            shutil.copy(os.path.join(REAL, '4hhb.cif.gz'), os.path.join(tmp, 'in.cif.gz'))
            for line in commands:
                with self.subTest(command=line):
                    line = line.replace('1brs.cif', 'in.cif.gz').replace('in.cif ', 'in.cif.gz ')
                    if line.endswith('in.cif'):
                        line += '.gz'
                    if 'in.pdb' in line:
                        self.assertEqual(self.shell('mmcif_topdb in.cif.gz > in.pdb', tmp), 0)
                    self.assertEqual(self.shell(line, tmp), 0, line)
        finally:
            shutil.rmtree(tmp)

    def shell(self, line, cwd):
        """Run a shell line, with each mmcif_* command run by this Python; its exit status."""
        line = re.sub(r'\bmmcif_([a-z0-9]+)\b', lambda m: '{} -m mmciftools.mmcif_{}'.format(
            shlex.quote(sys.executable), m.group(1)), line)
        env = dict(os.environ, PYTHONPATH=ROOT)
        proc = subprocess.run(line, shell=True, cwd=cwd, env=env, stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE)
        if proc.returncode:
            print(proc.stderr.decode('utf-8')[:300])
        return proc.returncode


if __name__ == '__main__':
    unittest.main()
