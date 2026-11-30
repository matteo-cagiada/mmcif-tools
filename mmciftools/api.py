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
Runs the mmcif-tools from Python, in this process, as on the command line.

    import mmciftools

    text = mmciftools.run('selchain', '-A', '1abc.cif')          # the output, as text
    text = mmciftools.run('delentity', '-non-polymer,water', input=text)
    mmciftools.run('reres', '-1', input=text, output='clean.cif')   # written to a file

    clean = mmciftools.pipeline('selchain -A', 'delentity -non-polymer,water', 'reres -1',
                                path='1abc.cif')                   # several tools in a row
    info = mmciftools.report('info', '1abc.cif')                  # a dict, from --json

A tool is named with or without its mmcif_ prefix, and takes the arguments
of its command line (mmcif_<name> --help). Each call runs the tool's main()
with sys.argv, stdin, stdout and stderr redirected, so the results are those
of the command, byte for byte: mmCIF text in, mmCIF text out. Input comes
from a file named in the arguments, or else from `input` (text, or bytes,
plain or gzip-compressed). A failure raises ToolError, with the tool's
message; warnings that the tool prints come as ToolWarning (see the warnings
module). Calls are serialized by a lock, as they redirect the standard
streams of the process: to run tools in parallel, run the commands in
subprocesses.
"""

import contextlib
import gzip
import io
import json
import os
import shlex
import sys
import threading
import warnings

from mmciftools import _catalog, _cif

__all__ = ['Result', 'ToolError', 'ToolWarning', 'call', 'pipeline', 'report', 'run', 'tools']

# The tools whose report --json prints as JSON (mmciftools.report()).
JSON_TOOLS = ('blocks', 'chkensemble', 'gap', 'info', 'validate', 'wc')

_LOCK = threading.RLock()


class ToolError(Exception):
    """A tool failed: its exit status was not 0.

    `message` is the tool's error (its ERROR!! line, or the last line of its
    report, as for an mmCIF file that mmcif_validate finds not valid);
    `status` is the exit status (1: the input could not be processed, or a
    check failed; 2: a mistake in the arguments); `stdout` and `stderr` are
    the full output.
    """

    def __init__(self, tool, status, message, stdout='', stderr=''):
        super().__init__('mmcif_{}: {}'.format(tool, message))
        self.tool, self.status, self.message, self.stdout, self.stderr = tool, status, message, stdout, stderr


class ToolWarning(UserWarning):
    """What a tool printed on stderr when it succeeded (e.g. mmcif_reres --label)."""


class Result:
    """What a tool wrote and its exit status: `status`, `stdout` (None when
    written to a file) and `stderr`."""

    __slots__ = ('tool', 'status', 'stdout', 'stderr')

    def __init__(self, tool, status, stdout, stderr):
        self.tool, self.status, self.stdout, self.stderr = tool, status, stdout, stderr

    def __repr__(self):
        return 'Result(tool={!r}, status={}, stdout={} characters, stderr={!r})'.format(
            self.tool, self.status, None if self.stdout is None else len(self.stdout), self.stderr[:80])


def tools():
    """The names of the tools (mmcif_...), by group."""
    return _catalog.tools()


def _name(tool):
    """The short name of a tool ('selchain' for 'selchain' or 'mmcif_selchain')."""
    name = os.fspath(tool)
    name = name[len('mmcif_'):] if name.startswith('mmcif_') else name
    if 'mmcif_' + name not in _catalog.tools():
        raise ValueError('No tool named {!r}: mmciftools.tools() lists them'.format(tool))
    return name


def _stdin(data):
    """A text stream to stand for standard input: `data` as text (bytes are decoded, gzip ones uncompressed)."""
    if data is None:
        data = ''
    if isinstance(data, (bytes, bytearray)):
        data = bytes(data)
        if data[:2] == b'\x1f\x8b':
            data = gzip.decompress(data)
        data = data.decode(_cif.ENCODING, _cif.ERRORS)
    if not isinstance(data, str):
        raise TypeError('input must be text or bytes, not {}'.format(type(data).__name__))
    return io.StringIO(data, newline='')


def _message(stdout, stderr, status):
    """The message of a failure: the ERROR!! line, else the last line written."""
    for line in stderr.splitlines():
        if line.startswith('ERROR!! '):
            return line[len('ERROR!! '):]
    for text in (stderr, stdout or ''):
        lines = [line for line in text.splitlines() if line.strip()]
        if lines:
            return lines[-1]
    return 'exit status {}'.format(status)


@contextlib.contextmanager
def _directory(path):
    if path is None:
        yield
        return
    before = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(before)


def call(tool, *args, input=None, output=None, cwd=None):
    """Run a tool and return its Result, whatever its exit status.

    args: the command-line arguments (strings, path-like objects or numbers).
    input: text or bytes for standard input, read when args name no file.
    output: a path to write the output to, instead of returning it as text.
    cwd: the directory to run in (the split tools write their files there).
    """
    name = _name(tool)
    module = __import__('mmciftools.mmcif_' + name, fromlist=['main'])
    argv = ['mmcif_' + name] + [os.fspath(a) if isinstance(a, os.PathLike) else str(a) for a in args]
    err = io.StringIO()
    with _LOCK:
        if output is not None:
            out = open(os.fspath(output), 'w', encoding=_cif.ENCODING, errors=_cif.ERRORS, newline='')
        else:
            out = io.StringIO(newline='')
        saved = sys.argv, sys.stdin, sys.stdout, sys.stderr
        status = 0
        try:
            sys.argv, sys.stdin, sys.stdout, sys.stderr = argv, _stdin(input), out, err
            with _directory(cwd):
                try:
                    module.main()
                except SystemExit as exc:
                    if isinstance(exc.code, str):
                        err.write(exc.code + '\n')
                        status = 1
                    else:
                        status = exc.code or 0
        finally:
            sys.argv, sys.stdin, sys.stdout, sys.stderr = saved
            text = None if output is not None else out.getvalue()
            out.close()
    return Result(name, status, text, err.getvalue())


def run(tool, *args, input=None, output=None, cwd=None):
    """Run a tool and return its output as text (None when written to
    `output`); raise ToolError if it fails. The arguments are those of call()."""
    result = call(tool, *args, input=input, output=output, cwd=cwd)
    if result.status != 0:
        raise ToolError(result.tool, result.status, _message(result.stdout, result.stderr, result.status),
                        result.stdout or '', result.stderr)
    if result.stderr:
        warnings.warn(result.stderr.rstrip('\n'), ToolWarning, stacklevel=2)
    return result.stdout


def _step(step):
    """(tool, [arguments]) of a pipeline step: 'selchain -A' or ['selchain', '-A']."""
    parts = shlex.split(step) if isinstance(step, str) else [os.fspath(p) if isinstance(p, os.PathLike)
                                                              else str(p) for p in step]
    if not parts:
        raise ValueError('An empty step in the pipeline')
    return parts[0], parts[1:]


def pipeline(*steps, path=None, input=None, output=None, cwd=None):
    """Run tools one after the other, each reading the output of the one
    before, and return the output of the last as text (None when written to
    `output`); raise ToolError at the first that fails.

    steps: each a string as on the command line ('selchain -A'), or a list
    (['selchain', '-A']); the mmcif_ prefix is optional.
    path: the file the first step reads; or else input, text or bytes.
    """
    if not steps:
        raise ValueError('A pipeline needs at least one step')
    text = input
    for i, step in enumerate(steps):
        tool, args = _step(step)
        if i == 0 and path is not None:
            args = args + [os.fspath(path)]
        last = i == len(steps) - 1
        text = run(tool, *args, input=text, output=output if last else None, cwd=cwd)
    return text


def report(tool, *args, input=None):
    """Run a tool that prints a report (info, wc, validate, gap, chkensemble,
    blocks) with --json, and return the report as a dict, whatever the exit
    status (mmcif_validate exits with 1 when it finds errors: see 'valid').
    Raise ToolError if the tool fails without a report."""
    name = _name(tool)
    if name not in JSON_TOOLS:
        raise ValueError('mmcif_{} has no --json report; report() runs {}'.format(
            name, ', '.join('mmcif_' + t for t in JSON_TOOLS)))
    result = call(name, '--json', *args, input=input)
    text = result.stdout.strip()
    if not text.startswith('{'):
        raise ToolError(name, result.status, _message(result.stdout, result.stderr, result.status),
                        result.stdout, result.stderr)
    return json.loads(text)

