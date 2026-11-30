"""mmcif-tools: small command-line tools for mmCIF files, inspired by pdb-tools.

The tools also run from Python (see mmciftools.api):

    import mmciftools
    text = mmciftools.run('selchain', '-A', '1abc.cif')
    info = mmciftools.report('info', '1abc.cif')
"""

__version__ = '0.3.1'

_API = ('Result', 'ToolError', 'ToolWarning', 'call', 'pipeline', 'report', 'run', 'tools')


def __getattr__(name):
    # The Python API is imported when first used, so that the tools (which import this package) do not load it.
    if name in _API:
        from mmciftools import api
        return getattr(api, name)
    raise AttributeError('module {!r} has no attribute {!r}'.format(__name__, name))


def __dir__():
    return sorted(list(globals()) + list(_API))
