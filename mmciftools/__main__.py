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

"""
Lists the mmcif-tools, and prints their version, citation, reference or the
instructions for AI agents.

Each tool is its own command, mmcif_<name>, with its own --help. This
command only describes them; it is also run as python -m mmciftools.

Usage:
    mmcif-tools [--version | cite | reference | skill [--body]]

Example:
    mmcif-tools                # the tools, by group, with one line each
    mmcif-tools --version      # the version installed
    mmcif-tools cite           # how to cite mmcif-tools (text and BibTeX)
    mmcif-tools reference      # the --help text of every tool
    mmcif-tools skill          # instructions for AI agents, as a SKILL.md
    mmcif-tools skill --body   # the same without its front matter (AGENTS.md)

This program is part of the mmcif-tools suite.
"""

import sys

from mmciftools import __version__, _catalog, _cif, _cli, _skill


def listing():
    """The tools, by group, with the first paragraph of their --help."""
    tools = _catalog.tools()
    width = max(len(t) for t in tools) + 2
    out = ['mmcif-tools {}: {} tools. Each reads an mmCIF file (or standard input) and writes to standard '
           'output; run mmcif_<name> --help for its usage.\n'.format(__version__, len(tools))]
    for group, names in _catalog.GROUPS:
        out.append('\n{}\n'.format(group))
        for name in names:
            tool = 'mmcif_' + name
            out.append('  {}{}\n'.format(tool.ljust(width), _catalog.summary(tool)))
    out.append('\nmmcif-tools reference prints every help text; mmcif-tools cite, how to cite mmcif-tools; '
               'mmcif-tools skill, instructions for AI agents.\n')
    return ''.join(out)


def reference():
    """The --help text of every tool, by group."""
    out = ['mmcif-tools {}: the --help text of every tool.\n'.format(__version__)]
    for group, names in _catalog.GROUPS:
        out.append('\n# {}\n'.format(group))
        for name in names:
            out.append('\n## mmcif_{}\n\n{}\n'.format(name, _catalog.doc('mmcif_' + name).rstrip()))
    return ''.join(out)


def cite():
    text, bibtex = _catalog.citation()
    return ('If you use mmcif-tools in your work, please cite it, with the version you used:\n\n'
            '    {}\n\n'
            'This DOI stands for every version; each version also has its own DOI on Zenodo.\n\n'
            'BibTeX:\n\n{}\n'.format(text, bibtex))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv == ['--help']:
        text = __doc__.lstrip('\n')
    elif argv == ['--version']:
        text = 'mmcif-tools {}\n'.format(__version__)
    elif not argv:
        text = listing()
    elif argv == ['cite']:
        text = cite()
    elif argv == ['reference']:
        text = reference()
    elif argv in (['skill'], ['skill', '--body']):
        text = _skill.skill(body_only=len(argv) == 2)
    else:
        sys.stderr.write('ERROR!! Unexpected argument: {!r}\n'.format(' '.join(argv)))
        sys.stderr.write(__doc__.lstrip('\n'))
        sys.exit(_cli.USAGE)
    out = _cif.stdout()
    try:
        out.write(text)
        out.flush()
    except OSError as err:  # e.g. mmcif-tools reference | head
        if not _cif.pipe_closed(err):
            raise
        _cif.silence_stdout()
    sys.exit(0)


if __name__ == '__main__':
    main()
