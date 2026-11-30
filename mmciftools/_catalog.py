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

"""
The tools of mmcif-tools, by group, and how to cite the package: read by the
`mmcif-tools` command and by tools/make_docs.py (the tool reference, llms.txt).
"""

import importlib

from mmciftools import __version__

# The groups of the tool reference and of the `mmcif-tools` list (Fig. 1 of the paper), without the mmcif_
# prefix. web/app/runner.py keeps the same list for the in-browser menu (a test checks they agree).
GROUPS = [
    ('Fetch / convert', ['fetch', 'topdb', 'frompdb']),
    ('Select / delete', ['selchain', 'delchain', 'selres', 'delres', 'selresname', 'delresname',
                         'selatom', 'selelem', 'delelem', 'selhetatm', 'delhetatm', 'selentity',
                         'delentity', 'selaltloc', 'selmodel', 'head', 'delmeta', 'keepcoord', 'intersect']),
    ('Edit', ['chain', 'rplchain', 'reres', 'shiftres', 'fixinsert', 'delinsertion', 'reatom',
              'rplresname', 'uniqname', 'element', 'b', 'occ']),
    ('Identifiers', ['label2auth', 'auth2label']),
    ('Models, files and assemblies', ['splitchain', 'splitmodel', 'mkensemble', 'chkensemble',
                                      'merge', 'assembly']),
    ('Categories and data blocks', ['cat', 'delcat', 'keepcat', 'rebuildmeta', 'blocks']),
    ('Inspect / format', ['info', 'wc', 'tofasta', 'gap', 'sort', 'tidy', 'validate']),
]

# The Zenodo DOI of all versions (it resolves to the latest); each version also has its own DOI on Zenodo.
DOI = '10.5281/zenodo.23966235'
TITLE = 'mmcif-tools: command-line tools for mmCIF files'
AUTHORS = [('Cagiada', 'Matteo')]
YEAR = 2026


def tools():
    """The tool names (mmcif_...), in the order of GROUPS."""
    return ['mmcif_' + tool for _, names in GROUPS for tool in names]


def doc(tool):
    """The --help text of a tool (mmcif_...)."""
    return importlib.import_module('mmciftools.' + tool).__doc__.strip('\n')


def summary(tool):
    """The first paragraph of a tool's --help text, on one line."""
    return ' '.join(doc(tool).strip().split('\n\n', 1)[0].split())


def citation():
    """How to cite this version: a sentence and a BibTeX entry."""
    names = ', '.join('{}, {}.'.format(last, first[0]) for last, first in AUTHORS)
    text = '{} ({}). {}, version {}. Zenodo. https://doi.org/{}'.format(names, YEAR, TITLE, __version__, DOI)
    bibtex = '\n'.join([
        '@software{{{}{}mmciftools,'.format(AUTHORS[0][0].lower(), YEAR),
        '  author    = {{{}}},'.format(' and '.join('{}, {}'.format(last, first) for last, first in AUTHORS)),
        '  title     = {{{{{}}}}},'.format(TITLE),
        '  version   = {{{}}},'.format(__version__),
        '  publisher = {Zenodo},',
        '  year      = {{{}}},'.format(YEAR),
        '  doi       = {{{}}},'.format(DOI),
        '  url       = {{https://doi.org/{}}}'.format(DOI),
        '}',
    ])
    return text, bibtex
