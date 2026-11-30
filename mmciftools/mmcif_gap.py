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
Finds gaps between consecutive protein residues in an mmCIF file.

Detects gaps both by a distance criterion (consecutive alpha carbons more
than 4.0 A apart) and by discontinuous residue numbering, within each chain
and model. Only applies to protein residues (ATOM records), as pdb_gap. The
output lines are those of pdb_gap; unlike pdb_gap, 52 followed by 52A is
not a gap, and the second alpha carbon of a residue with alternate
locations is not compared with the first.

Chains and residue numbers are auth identifiers (label ones with --label).

With --json, prints one JSON object: count, and gaps, each with its model,
chain, the residues before and after it (resname, number, icode), and the
distance between their alpha carbons (in A; null for a gap in the
numbering only).

Usage:
    mmcif_gap <cif file>
    mmcif_gap --json <cif file>

Example:
    mmcif_gap 1abc.cif

This program is part of the mmcif-tools suite.
"""

import sys

from mmciftools import _atoms, _cif, _cli

NULLS = ('.', '?')
MAX_CA_DISTANCE = 4.0
FMT_DISTANCE = '{0}:{1}{2} < {3:7.2f}A > {4}:{5}{6}\n'
FMT_SEQUENCE = '{0}:{1}{2} < Seq. Gap > {3}:{4}{5}\n'


def check_input(args):
    """Return (file handle, identifier scheme)."""
    fhandle, _, scheme = _cli.parse_args(args, __doc__, takes_option=False)
    return fhandle, scheme


def gaps(fhandle, scheme=None):
    """Yield each gap as (model, chain, (resname, number, icode) before it, (resname, number, icode) after it,
    distance between the alpha carbons, or None for a gap in the numbering only)."""
    prev = None  # (model, chain, resname, number, icode, x, y, z)
    for ev in _cif.parse(fhandle):
        if type(ev) is _cif.Row:
            values = ev.values
            if (values[f.atom] != 'CA' or (f.group is not None and values[f.group] != 'ATOM')
                    or (f.element is not None and values[f.element].upper() != 'C')):
                continue
            number = _atoms.as_int(values[f.resnum])
            if number is None:
                continue
            model = values[f.model] if f.model is not None else None
            icode = values[f.icode] if f.icode is not None else '?'
            icode = '' if icode in NULLS else icode
            here = (model, values[f.chain], values[f.resname], number, icode,
                    float(values[x]), float(values[y]), float(values[z]))
            if prev is not None and prev[:2] == here[:2]:
                if prev[3:5] == here[3:5]:
                    continue  # another alpha carbon of the same residue (altloc)
                distance = sum((a - b) ** 2 for a, b in zip(prev[5:], here[5:])) ** 0.5
                if distance > MAX_CA_DISTANCE:
                    yield model, here[1], prev[2:5], here[2:5], distance
                elif here[3] not in (prev[3], prev[3] + 1):
                    yield model, here[1], prev[2:5], here[2:5], None
            prev = here
        elif type(ev) is _cif.Loop:
            f = _atoms.Fields(ev, scheme)
            f.need('atom', 'chain', 'resnum', 'resname')
            for column in ('Cartn_x', 'Cartn_y', 'Cartn_z'):
                if column not in ev:
                    raise _cif.CIFError('{} has no {} column (needed here)'.format(ev.category, column), ev.lineno)
            x, y, z = (ev.index(c) for c in ('Cartn_x', 'Cartn_y', 'Cartn_z'))
            prev = None


def run(fhandle, scheme=None):
    """Yield the report lines."""
    count = 0
    for _, chain, before, after, distance in gaps(fhandle, scheme):
        count += 1
        left = (chain, before[0], '{}{}'.format(before[1], before[2]))
        right = (chain, after[0], '{}{}'.format(after[1], after[2]))
        if distance is not None:
            yield FMT_DISTANCE.format(*(left + (distance,) + right))
        else:
            yield FMT_SEQUENCE.format(*(left + right))
    yield 'Found {} gap(s) in the structure\n'.format(count)


def as_data(fhandle, scheme=None):
    """({"count": n, "gaps": [...]}, exit status 0), for --json."""
    found = [{'model': model, 'chain': chain,
              'before': {'resname': before[0], 'number': before[1], 'icode': before[2]},
              'after': {'resname': after[0], 'number': after[1], 'icode': after[2]},
              'distance': None if distance is None else round(distance, 2)}
             for model, chain, before, after, distance in gaps(fhandle, scheme)]
    return {'count': len(found), 'gaps': found}, 0


def main():
    as_json, args = _cli.take_flag(sys.argv[1:], '--json')
    fhandle, scheme = check_input(args)
    if as_json:
        _cli.output_json(as_data, fhandle, scheme, fhandle=fhandle)
    _cli.output_text(_cli.lazy(run, fhandle, scheme), fhandle)


if __name__ == '__main__':
    main()
