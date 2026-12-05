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
"""The documentation is in step with the tools."""

import importlib.util
import json
import os
import re
import subprocess
import sys
import unittest

from support import ROOT  # noqa: E402

from mmciftools import __version__  # noqa: E402

PLUGIN = os.path.join(ROOT, 'plugins', 'mmcif-tools')  # the Claude Code plugin


def make_docs():
    return load(os.path.join(ROOT, 'tools', 'make_docs.py'))


def load(path):
    spec = importlib.util.spec_from_file_location(os.path.splitext(os.path.basename(path))[0], path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@unittest.skipUnless(os.path.isfile(os.path.join(ROOT, 'tools', 'make_docs.py')),
                     'tools/ is not part of the source distribution')
class TestDocs(unittest.TestCase):

    def test_pages_are_up_to_date(self):
        for path, text in make_docs().outputs().items():
            name = os.path.relpath(path, ROOT)
            with self.subTest(page=name), open(path, encoding='utf-8') as fh:
                self.assertEqual(fh.read(), text, '{} is out of date: run python tools/make_docs.py'.format(name))

    def test_site_links_go_to_pages_or_the_web(self):
        pages = make_docs().site_pages()
        names = set(pages) | {'tools.md'}
        for name, text in pages.items():
            for url in re.findall(r'\]\(([^)\s]+)\)', text):
                with self.subTest(page=name, url=url):
                    self.assertTrue(url.startswith(('https://', 'http://', '#')) or url.split('#')[0] in names)

    def test_readme_sections_move_with_their_links(self):
        docs = make_docs()
        readme = ('# T\n\nIntro, see [b](#b-c).\n\n## B c\n\n### Sub\n\n```bash\n### a comment\n```\n\n'
                  '[r](README.md) [l](LICENSE) [t](docs/tools.md#mmcif_wc)\n')
        sections = docs.readme_sections(readme)
        self.assertEqual(list(sections), ['', 'B c'])
        self.assertEqual(docs.promote(sections['B c']),
                         '## Sub\n\n```bash\n### a comment\n```\n\n'
                         '[r](README.md) [l](LICENSE) [t](docs/tools.md#mmcif_wc)\n')
        anchors = {'b-c': 'b.md', 'sub': 'b.md#sub'}
        self.assertEqual(docs.relink(sections[''], anchors, 'index.md'), '# T\n\nIntro, see [b](b.md).\n')
        self.assertTrue(docs.relink(sections['B c'], anchors, 'b.md').endswith(
            '[r](index.md) [l](https://github.com/matteo-cagiada/mmcif-tools/blob/main/LICENSE) '
            '[t](tools.md#mmcif_wc)\n'))
        self.assertEqual(docs.relink('[s](#sub)', anchors, 'b.md'), '[s](#sub)')
        with self.assertRaises(SystemExit):
            docs.relink('[x](#nowhere)', anchors, 'b.md')

    def test_documentation_links_become_pages(self):
        docs = make_docs()
        site = docs.SITE
        self.assertEqual(docs.relink('[t]({0}docs/tools/#mmcif_wc) [d]({0}docs/) [a]({0}app/) [h]({0})'.format(site),
                                     {}, 'x.md'),
                         '[t](tools.md#mmcif_wc) [d](index.md) [a]({0}app/) [h]({0})'.format(site))

    @unittest.skipUnless(os.path.isfile(os.path.join(ROOT, 'web', 'app', 'runner.py')), 'no web/app/')
    def test_app_menu_follows_the_tool_reference(self):
        runner = load(os.path.join(ROOT, 'web', 'app', 'runner.py'))
        self.assertEqual(runner.GROUPS, make_docs().GROUPS)
        tools = json.loads(runner.tools())
        self.assertEqual(sorted('mmcif_' + t['name'] for t in tools), sorted(make_docs().console_scripts()))
        self.assertNotIn('Other', {t['group'] for t in tools})

    @unittest.skipUnless(os.path.isdir(os.path.join(ROOT, 'web')), 'no web/')
    def test_website_links_to_the_documentation_exist(self):
        docs = make_docs()
        anchors = {}  # page: the anchors of its headings
        for path, text in docs.outputs().items():
            heads = [line for line, code in docs.code_lines(text) if not code and re.match(r'#{1,6} ', line)]
            anchors[os.path.basename(path)[:-3]] = {docs.slug(h.lstrip('#').strip()) for h in heads}
        for page, base in (('web/index.html', 'docs/'), ('web/app/index.html', '../docs/')):
            with open(os.path.join(ROOT, page), encoding='utf-8') as fh:
                links = re.findall(r'href="{}([^"#]*)#?([^"]*)"'.format(re.escape(base)), fh.read())
            self.assertTrue(links)
            for path, anchor in links:
                with self.subTest(page=page, link=path + '#' + anchor):
                    name = path.strip('/') or 'index'
                    self.assertIn(name, anchors)
                    if anchor:
                        self.assertIn(anchor, anchors[name])

    def test_llms_txt_links_to_files_of_the_repository(self):
        docs = make_docs()
        links = re.findall(r'\]\(([^)]+)\)', docs.llms_txt())
        raw = [u[len(docs.RAW):] for u in links if u.startswith(docs.RAW)]
        self.assertEqual(len(raw), len(docs.LLMS_PAGES) + 2)  # the pages, the skill and the changelog
        for path in raw:
            with self.subTest(path=path):
                self.assertTrue(os.path.isfile(os.path.join(ROOT, path)))
        self.assertEqual({p for p, _, _ in docs.LLMS_PAGES} - set(os.listdir(os.path.join(ROOT, 'docs'))), set())

    def test_readme_lists_every_tool(self):
        with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as fh:
            readme = fh.read()
        missing = [t for t in make_docs().console_scripts() if '`{}`'.format(t) not in readme]
        self.assertEqual(missing, [])

    def test_every_tool_answers_help(self):
        for tool in make_docs().console_scripts():
            with self.subTest(tool=tool):
                proc = subprocess.run([sys.executable, '-m', 'mmciftools.' + tool, '--help'],
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=ROOT)
                self.assertEqual(proc.returncode, 0)
                self.assertIn(b'Usage:', proc.stdout)
                self.assertIn(b'This program is part of the mmcif-tools suite.', proc.stdout)

    def test_versions_agree(self):
        with open(os.path.join(ROOT, 'CITATION.cff'), encoding='utf-8') as fh:
            self.assertIn('version: {}\n'.format(__version__), fh.read())
        with open(os.path.join(ROOT, 'CHANGELOG.md'), encoding='utf-8') as fh:
            self.assertIn('## {} '.format(__version__), fh.read())
        # Claude Code and the plugin directory update an installed plugin only when this version changes.
        with open(os.path.join(PLUGIN, '.claude-plugin', 'plugin.json'), encoding='utf-8') as fh:
            self.assertEqual(json.load(fh)['version'], __version__)

    def test_claude_code_plugin(self):
        """The repository is a Claude Code marketplace whose one plugin, plugins/mmcif-tools, holds only the skill,
        and that plugin meets the checks of Anthropic's plugin directory."""
        with open(os.path.join(PLUGIN, '.claude-plugin', 'plugin.json'), encoding='utf-8') as fh:
            plugin = json.load(fh)
        with open(os.path.join(ROOT, '.claude-plugin', 'marketplace.json'), encoding='utf-8') as fh:
            marketplace = json.load(fh)
        self.assertEqual(plugin['name'], 'mmcif-tools')
        # Without displayName, the directory shows the name as "Mmcif Tools".
        self.assertEqual(plugin['displayName'], 'mmcif-tools')
        self.assertEqual(marketplace['name'], 'mmcif-tools')
        self.assertEqual([(p['name'], p['source']) for p in marketplace['plugins']],
                         [('mmcif-tools', './plugins/mmcif-tools')])
        for key in ('description', 'author', 'version', 'license'):
            self.assertIn(key, plugin)
        # The links of the directory's listing: the privacy policy and terms of use are a page of the website.
        for key in ('homepage', 'documentationUrl', 'supportUrl', 'privacyPolicyUrl', 'termsOfServiceUrl'):
            self.assertTrue(plugin[key].startswith('https://'), key)
        docs = make_docs()
        self.assertIn('privacy.md', [page for page, _, _ in docs.PAGES])
        self.assertEqual(plugin['privacyPolicyUrl'], docs.DOCUMENTATION + 'privacy/')
        self.assertEqual(plugin['termsOfServiceUrl'], docs.DOCUMENTATION + 'privacy/#terms-of-use')
        self.assertIn('\n## Terms of use\n', docs.read('README.md'))
        # Everything in the folder (the directory holds any other file, or a binary one, for a reviewer).
        files = sorted(os.path.relpath(os.path.join(d, f), PLUGIN).replace(os.sep, '/')
                       for d, _, names in os.walk(PLUGIN) for f in names
                       if f != '.DS_Store' and not f.endswith('.swp'))  # git-ignored
        self.assertEqual(files, ['.claude-plugin/icon.png', '.claude-plugin/plugin.json', 'LICENSE', 'README.md',
                                 'skills/mmcif-tools/SKILL.md'])
        for name in files:
            limit = 2 * 1024 * 1024 if name.endswith('.png') else 256 * 1024
            self.assertLess(os.path.getsize(os.path.join(PLUGIN, name)), limit, name)
        # The listing's icon: a square PNG of 512 to 2048 pixels a side (width and height from its IHDR chunk).
        with open(os.path.join(PLUGIN, '.claude-plugin', 'icon.png'), 'rb') as fh:
            head = fh.read(24)
        self.assertEqual(head[:8], b'\x89PNG\r\n\x1a\n')
        width, height = int.from_bytes(head[16:20], 'big'), int.from_bytes(head[20:24], 'big')
        self.assertEqual(width, height)
        self.assertTrue(512 <= width <= 2048, width)
        with open(os.path.join(ROOT, 'LICENSE'), encoding='utf-8') as a, \
                open(os.path.join(PLUGIN, 'LICENSE'), encoding='utf-8') as b:
            self.assertEqual(a.read(), b.read())
        # The README is the listing's description: at least 40 words outside code blocks, and the right tool count.
        with open(os.path.join(PLUGIN, 'README.md'), encoding='utf-8') as fh:
            readme = fh.read()
        self.assertGreaterEqual(len(re.sub(r'```.*?```', '', readme, flags=re.S).split()), 40)
        self.assertIn('{} small command-line tools'.format(len(make_docs().console_scripts())), readme)
        with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as fh:
            self.assertIn('/plugin install {}@{}\n'.format(plugin['name'], marketplace['name']), fh.read())

if __name__ == '__main__':
    unittest.main()
