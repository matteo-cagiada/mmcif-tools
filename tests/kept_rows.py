"""Rows a tool removed without a reason (and rows it kept that have one): a helper of test_chains.py, not a test
module. It checks the engine (mmciftools/_refs.py) from outside: the stale-row checks (_refs.problems(), gemmi's
parent check) cannot see a row removed that should have stayed.

Every row of the input's tables (first data block, all but _atom_site) gets a tag column; the tool runs on the
tagged file; a tag missing from the output is a removed row. Each row of the input is then given the reasons it
should go, from the atoms of the input and of the output only (not from the engine's View):
  - it names a chain, residue or atom that had atoms and has none left (by its label or author ids, as look()),
    or an _atom_site_anisotrop row's atom (by its id) is gone,
  - its chain, model, molecule (entity), kind of residue, or the polymer of its author chain has no atoms left,
  - a conformer it names (alt id) has no atoms left (at its atom, else its residue; told apart by coordinates,
    as the kept conformer loses its label),
  - a range with no residue left inside, a list of chains with none left,
  - a position of the sequence that no kept chain has (atoms there, or none there in the input: unobserved),
  - its parent row (CHILDREN) went, or it has no child row left (EMPTIED).
A removed row with no reason is reported; so is a kept row with one (a stale row, cross-checking problems()).
"""
import io

import support  # noqa: F401 (puts the repository on sys.path)
from mmciftools import _atoms, _cif, _refs

TAG = 'zz_kept_check_tag'
NULLS = ('.', '?')


def _n(v):
    return '' if v in NULLS else v


def _int(v):
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


def events(text, categories=_cif.ALL):
    return _cif.parse(io.StringIO(text, newline=''), categories)


def write(evs):
    out = io.StringIO()
    _cif.write(evs, out)
    return out.getvalue()


def tag(text):
    """(tagged text, {tag: (category, Row of the input)}): a tag column on every table but _atom_site, first
    data block only."""
    rows = {}

    def gen():
        block, loop, n = 0, None, 0
        for ev in events(text):
            t = type(ev)
            if t is _cif.DataBlock:
                block += 1
            elif t is _cif.Loop:
                if block > 1 or ev.category.lower() == '_atom_site':
                    loop = None
                else:
                    loop = ev.with_columns(ev.columns + [TAG])
                    yield loop
                    continue
            elif t is _cif.Row and loop is not None:
                n += 1
                value = 't{}'.format(n)
                rows[value] = (loop.category.lower(), ev)
                ev = ev.moved(loop, {TAG: value})
            yield ev
    return write(gen()), rows


def kept_tags(text):
    """The tags in an output (first data block)."""
    out, block = set(), 0
    for ev in events(text):
        if type(ev) is _cif.DataBlock:
            block += 1
            if block > 1:
                break
        elif type(ev) is _cif.Row and TAG in ev.loop:
            out.add(ev[TAG])
    return out


def strip(text):
    """The text without the tag column (to compare with the untagged run)."""
    def gen():
        loops = {}
        for ev in events(text):
            t = type(ev)
            if t is _cif.Loop and TAG in ev:
                new = ev.with_columns([c for c in ev.columns if c != TAG])
                loops[ev] = new
                yield new
                continue
            if t is _cif.Row and ev.loop in loops:
                skip = ev.loop.index(TAG)
                ev = _cif.Row(loops[ev.loop], [v for i, v in enumerate(ev.values) if i != skip])
            yield ev
    return write(gen())


def tables(text):
    """{category: [tuple(values)]} of the first block, tag column left out (for comparing runs)."""
    out, block = {}, 0
    for ev in events(text):
        if type(ev) is _cif.DataBlock:
            block += 1
            if block > 1:
                break
        elif type(ev) is _cif.Row:
            out.setdefault(ev.loop.category.lower(), []).append(
                tuple(_n(v) for c, v in zip(ev.loop.columns, ev.values) if c != TAG))
    return out


class Atoms:
    """What the atoms of a file (first block) have."""

    def __init__(self, text):
        self.chains = {'label_asym': set(), 'auth_asym': set()}
        self.models, self.entities, self.comps, self.polymers = set(), set(), set(), set()
        self.positions = {}  # (entity, label number) -> label chains with atoms there
        self.entity_chains = {}  # entity -> label chains
        self.alts = {}  # residue key (label or author ids) -> {alt id: {(atom name, x, y, z)}}
        self.coords = {}  # residue key -> {(atom name, x, y, z)} (a conformer keeps its coordinates, not its label)
        self.numbers = {}  # (role, chain) -> label numbers with atoms
        self.ids = set()  # atom ids (_atom_site_anisotrop names its atom by id)
        self.label_of = {}  # (author chain, author number, icode) -> label number (ranges named by author ids)
        loop = None
        for ev in events(text, ('_atom_site',)):
            if type(ev) is _cif.Loop:
                if loop is not None:
                    break
                loop = ev
                g = lambda c: ev.index(c) if c in ev else None  # noqa: E731
                la, aa, ent, seq = g('label_asym_id'), g('auth_asym_id'), g('label_entity_id'), g('label_seq_id')
                mod, lc, ac, alt = g('pdbx_PDB_model_num'), g('label_comp_id'), g('auth_comp_id'), g('label_alt_id')
                aseq, ins, ident = g('auth_seq_id'), g('pdbx_PDB_ins_code'), g('id')
                xyz = [g('Cartn_x'), g('Cartn_y'), g('Cartn_z')]
                name = g('label_atom_id') if 'label_atom_id' in ev else g('auth_atom_id')
                continue
            if type(ev) is not _cif.Row:
                continue
            v = ev.values
            get = lambda p: _n(v[p]) if p is not None else ''  # noqa: E731
            label, auth, entity, number = get(la), get(aa), get(ent), _int(get(seq))
            self.ids.add(get(ident))
            if label:
                self.chains['label_asym'].add(label)
            if auth:
                self.chains['auth_asym'].add(auth)
            if mod is not None:
                self.models.add(get(mod))
            if entity:
                self.entities.add(entity)
                if label:
                    self.entity_chains.setdefault(entity, set()).add(label)
                    if number is not None:
                        self.positions.setdefault((entity, number), set()).add(label)
            for p in (lc, ac):
                if get(p):
                    self.comps.add(get(p))
            if number is not None and auth:
                self.polymers.add(auth)
            if number is not None:
                if label:
                    self.numbers.setdefault(('label_asym', label), set()).add(number)
                if auth:
                    self.numbers.setdefault(('auth_asym', auth), set()).add(number)
                    self.label_of.setdefault((auth, get(aseq), get(ins)), number)
            a = get(alt)
            atom = (get(name),) + tuple(get(p) for p in xyz)
            for k in (('label', label, get(seq), get(lc)), ('auth', auth, get(aseq), get(ac), get(ins))):
                self.coords.setdefault(k, set()).add(atom)
                if a:
                    self.alts.setdefault(k, {}).setdefault(a, set()).add(atom)


def splice(inp, out):
    """The input's tables with the output's atoms (first block), for look()."""
    atoms = []
    for ev in events(out):
        if type(ev) is _cif.DataBlock and atoms:
            break
        if type(ev) in (_cif.Loop, _cif.Row, _cif.LoopEnd) and (
                ev.category if type(ev) is _cif.Loop else ev.loop.category).lower() == '_atom_site':
            atoms.append(ev)

    def gen():
        block, inside = 0, False
        for ev in events(inp):
            t = type(ev)
            if t is _cif.DataBlock:
                block += 1
            if block == 1 and t in (_cif.Loop, _cif.Row, _cif.LoopEnd):
                category = (ev.category if t is _cif.Loop else ev.loop.category).lower()
                if category == '_atom_site':
                    if t is _cif.Loop:
                        for a in atoms:
                            yield a
                    continue
            yield ev
    return write(gen())


def source(text):
    return _atoms.as_source(io.StringIO(text, newline=''))


class Reasons:
    """Why a row of the input should go, given the output's atoms."""

    def __init__(self, inp, out, inp_rows, out_tags):
        self.a, self.b = Atoms(inp), Atoms(out)
        self.look_a, self.look_b = _refs.look(source(inp)), _refs.look(source(splice(inp, out)))
        self.rows, self.kept = inp_rows, out_tags
        # keys of the parent rows of CHILDREN, and child counts of EMPTIED, in the input and the output
        self.parent_keys, self.child_counts = {}, {}
        for tag_, (category, row) in inp_rows.items():
            for parent, cols, child, child_cols in _refs.CHILDREN:
                if category == parent:
                    side = self.parent_keys.setdefault((parent, cols), ({}, set()))
                    key = tuple(row.get(c) for c in cols)
                    side[0][key] = side[0].get(key, 0) + 1
                    if tag_ in out_tags:
                        side[1].add(key)
            for table, cols, other, other_cols, _ in _refs.EMPTIED:
                if category == other:
                    side = self.child_counts.setdefault((other, other_cols), ({}, {}))
                    key = tuple(row.get(c) for c in other_cols)
                    side[0][key] = side[0].get(key, 0) + 1
                    side[1][key] = side[1].get(key, 0) + (1 if tag_ in out_tags else 0)
        self.alignments = {}  # ('ref', id) / ('align', id) -> entity
        for category, row in inp_rows.values():
            if category == '_struct_ref':
                self.alignments[('ref', row.get('id'))] = row.get('entity_id')
        for category, row in inp_rows.values():
            if category == '_struct_ref_seq':
                self.alignments[('align', row.get('align_id'))] = self.alignments.get(('ref', row.get('ref_id')))

    def gone(self, kind, name):
        """Had atoms in the input, none in the output."""
        a, b = getattr(self.a, kind), getattr(self.b, kind)
        return name in a and name not in b

    def chain_gone(self, role, name):
        return name in self.a.chains[role] and name not in self.b.chains[role]

    def position_gone(self, entity, number):
        if (entity, number) in self.b.positions:
            return False
        kept_chains = self.b.entity_chains.get(entity, set())
        had = self.a.positions.get((entity, number), set())
        return all(c in had for c in kept_chains)  # (no kept chain: the molecule is gone)

    def of(self, category, row):
        """The reasons a row of the input should go (empty: it should stay)."""
        out = []
        entity_col = _refs.ENTITY_TABLES.get(category)
        if entity_col is not None:
            entity = row.get(entity_col)
            if self.gone('entities', entity):
                out.append('molecule {} gone'.format(entity))
            if category == '_entity_poly_seq' and self.position_gone(entity, _int(row.get('num'))):
                out.append('position {} {} gone'.format(entity, row.get('num')))
        chainless = _refs.CHAINLESS.get(category)
        if chainless is not None and _n(row.get(chainless[0]) or '') == '':
            entity = self.alignments.get(('ref', row.get('ref_id')) if category == '_struct_ref_seq'
                                         else ('align', row.get('align_id')))
            numbers = [_int(row.get(c)) for c in chainless[1]]
            if entity is not None and None not in numbers:
                span = range(numbers[0], numbers[-1] + 1)
                if all(self.position_gone(entity, n) for n in span):
                    out.append('positions {} {}-{} gone'.format(entity, numbers[0], numbers[-1]))
        for parent, cols, child, child_cols in _refs.CHILDREN:
            if child == category:
                had, kept = self.parent_keys.get((parent, cols), ({}, set()))
                key = tuple(row.get(c) for c in child_cols)
                if key in had and key not in kept:
                    out.append('parent {} {} gone'.format(parent, key))
        for table, cols, other, other_cols, _ in _refs.EMPTIED:
            if table == category:
                had, left = self.child_counts.get((other, other_cols), ({}, {}))
                key = tuple(row.get(c) for c in cols)
                if had.get(key) and not left.get(key):
                    out.append('no {} left'.format(other))
        if category == '_atom_site_anisotrop' and self.gone('ids', _n(row.get('id') or '')):
            out.append('atom {} gone'.format(row.get('id')))
        table = _refs.TABLES.get(category)
        if table is None:
            return out
        model = _n(next((row[c] for c in _refs.MODELS if c in row.loop), ''))
        if model and self.a.models and self.gone('models', model):
            out.append('model {} gone'.format(model))
        have = self.look_a[0] if self.look_a else {}
        ends = {}
        for b in _refs.bind(row.loop):
            named = b.named(row.values)
            if not named:
                comp = b.comp(row.values)
                if comp and self.gone('comps', comp):
                    out.append('residue kind {} gone'.format(comp))
                continue
            role, name = _refs._chain_of(named)
            if self.chain_gone(role, name):
                out.append('chain {} gone'.format(name))
                continue
            if role == 'auth_asym' and named.get('label_seq') and self.gone('polymers', name):
                out.append('polymer of {} gone'.format(name))
            alt_cols = b.updates.get('alt')
            if alt_cols:
                alt = _n(row.values[alt_cols[0]])
                if alt:
                    lab = ('label', named.get('label_asym', ''), named.get('label_seq', ''), named.get('label_comp', ''))
                    aut = ('auth', named.get('auth_asym', ''), named.get('auth_seq', ''), named.get('auth_comp', ''),
                           named.get('icode', ''))
                    atom = named.get('label_atom') or named.get('auth_atom')  # a conformer of that atom only
                    for k in (lab, aut):
                        atoms = self.a.alts.get(k, {}).get(alt)
                        if atoms and atom:
                            atoms = {a for a in atoms if a[0] == atom}
                        if atoms and not atoms & self.b.coords.get(k, set()):
                            out.append('conformer {} of {} gone'.format(alt, ' '.join(k[1:])))
                            break
            shape = _refs._shape(named, have) if self.look_a else None
            removed = False
            if shape is not None:
                for compared in _refs._compared(shape, table, row):
                    key = _refs._key(named, compared)
                    if key in self.look_b[1].get(compared, ()):
                        break
                    if key in self.look_a[1].get(compared, ()):
                        removed = True
                        break
            if b.group.part:
                ends[b.group.part] = (named, removed)
            elif removed:
                out.append('{} {} gone'.format(b.group.name, _refs._describe(named)))
        if ends and any(r for _, r in ends.values()):
            beg, end = ends.get('beg'), ends.get('end')
            lo = _int(beg[0].get('label_seq')) if beg else None
            hi = _int(end[0].get('label_seq')) if end else None
            if beg and end and (lo is None or hi is None) and _refs._chain_of(beg[0])[0] == 'auth_asym':
                chain = beg[0]['auth_asym']  # author ids only: the label numbers of those residues
                lo, hi = (self.a.label_of.get((chain, e[0].get('auth_seq', ''), e[0].get('icode', ''))) for e in (beg, end))
            if lo is None or hi is None:
                out.append('range end gone, no label numbers to trim by')
            else:
                role, name = _refs._chain_of(beg[0])
                left = [n for n in self.b.numbers.get((role, name), ()) if lo <= n <= hi]
                if not left:
                    out.append('range {}-{} of {} empty'.format(lo, hi, name))
        for column, role in table.lists.items():
            value = row.get(column)
            if value is None or value in NULLS or entity_col is not None:
                continue
            names = [n.strip() for n in value.split(',')]
            if all(self.chain_gone(role, n) for n in names):
                out.append('no chain of {} left'.format(column))
        return out


def check(inp, outputs):
    """[(kind, category, line, reasons or '', row text)] over the outputs of one run on the tagged input."""
    tagged, rows = inp  # (tagged text, rows)
    found = []
    for out in outputs:
        kept = kept_tags(out)
        reasons = Reasons(tagged, out, rows, kept)
        for tag_, (category, row) in rows.items():
            why = reasons.of(category, row)
            if tag_ not in kept and not why:
                found.append(('removed without reason', category, row.lineno, '', ' '.join(row.values)[:160]))
            elif tag_ in kept and why:
                found.append(('kept with reason', category, row.lineno, '; '.join(why), ' '.join(row.values)[:160]))
    return found
