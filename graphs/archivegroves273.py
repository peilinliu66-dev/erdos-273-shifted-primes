"""Lossless grouped archive for E273 six-address proof inputs. Python 3.10+.

From graphs/: sample, pack ARCHIVE [--part-mib 1750], unpack ARCHIVE DEST.
Unpacking uses only the Python standard library and never overwrites files.
See E273-六地址证书归档.md for inputs, assumptions, and format.
"""
from __future__ import annotations

import argparse
import gzip
import json
import lzma
import os
import re
import struct
import sys
import tempfile
import time
from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAGIC = b'EG273B1\n'
PAIR = struct.Struct('<II')
WORD = struct.Struct('<I')
MAX_FRAME = 100 * 1024**2
MIB = 1024**2
MATCH_SUFFIX = '~^#=zh'


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def text(v):
    return json.dumps(v, ensure_ascii=True, separators=(',', ':'), allow_nan=False).encode('ascii')


def split_n(buf, n):
    require(0 <= n <= len(buf), 'truncated record')
    return buf[:n], buf[n:]


def prefix(buf):
    return WORD.pack(len(buf)) + buf


def take(buf):
    require(len(buf) >= 4, 'short length')
    return split_n(buf[4:], WORD.unpack_from(buf)[0])


class Columns:
    """Store small integers directly, large integers as lengths and little-endian bytes."""
    def __init__(self):
        self.out = bytearray()

    def vector(self, a):
        if isinstance(a, (bytes, bytearray)):
            self.out += WORD.pack(2*len(a))
            self.out += a
            return
        require(all(type(x) is int and x >= 0 for x in a), 'unsigned integers required')
        if max(a, default=0) < 256:
            self.vector(bytes(a))
            return
        sizes = bytes((x.bit_length()+7)//8 for x in a)
        self.out += WORD.pack(2*len(a)+1)
        self.out += sizes
        self.out += b''.join(x.to_bytes(n, 'little') for x, n in zip(a, sizes))

    def matrix(self, rows, width, delta=False):
        if not rows:
            for _ in range(width):
                self.vector(b'')
            return
        columns = list(zip(*rows, strict=True))
        require(len(columns) == width, 'unexpected matrix shape')
        if delta:
            a = columns[0]
            columns[0] = (a[0], *(y-x for x, y in zip(a, a[1:])))
        for col in columns:
            self.vector(col)

    def strategy(self, d):
        key, pure, policies, shifts, lifts, moves, weights, late, *extra = d
        require(len(extra) <= 1 and policies and not pure, 'strategy shape')
        alphabet = sorted(policies[0][-1])
        require(len(alphabet) == len(set(alphabet)) <= 256, 'priority alphabet')
        ident = {k: i for i, k in enumerate(alphabet)}
        gamma = {}
        priority = bytearray()
        coefficients, orders, cells, fees = [], [], [], []
        width = len(policies[0][3])
        for t, w, g, order, row in policies:
            require(len(row) == len(alphabet) and len(g) == 5 and len(order) == width,
                    'inconsistent policy dimensions')
            priority.extend(map(ident.__getitem__, row))
            for value in g:
                label = tuple(value) if type(value) is list else value
                coefficients.append(gamma.setdefault(label, len(gamma)))
            orders.extend(order)
            cells.append(t)
            fees.append(w)
        self.vector(priority)
        for a in (cells, fees, coefficients, orders):
            self.vector(a)
        lengths = [[t, len(p)] for t, p in shifts]
        self.matrix([row for _, s in shifts for row in s], 2)
        self.matrix(lifts, 3)
        self.matrix(moves, 5)
        self.matrix(weights, 6)
        self.matrix(late, 2, delta=True)
        return [key, pure, extra, alphabet, list(gamma), width, lengths]


class Reader:
    def __init__(self, raw):
        self.raw = raw

    def vector(self):
        require(len(self.raw) >= 4, 'short vector header')
        code = WORD.unpack_from(self.raw)[0]
        buf, self.raw = split_n(self.raw[4:], code//2)
        if not code & 1:
            return buf
        data, self.raw = split_n(self.raw, sum(buf))
        pos = 0
        out = []
        for k in buf:
            out.append(int.from_bytes(data[pos:pos+k], 'little'))
            pos += k
        return out

    def matrix(self, width, delta=False):
        cols = [self.vector() for _ in range(width)]
        if delta:
            cols[0] = accumulate(cols[0])
        return list(map(list, zip(*cols, strict=True)))

    def strategy(self, meta):
        key, pure, extra, alphabet, gamma, width, lengths = meta
        pr, cells, fees, gs, orders = (self.vector() for _ in range(5))
        n, m = len(cells), len(alphabet)
        require(len(fees) == n and len(pr) == n*m and len(gs) == n*5 and len(orders) == n*width,
                'strategy vector lengths')
        policy = []
        for i, (t, w) in enumerate(zip(cells, fees)):
            policy.append([t, w, [gamma[a] for a in gs[i*5:i*5+5]],
                           list(orders[i*width:(i+1)*width]),
                           list(map(alphabet.__getitem__, pr[i*m:(i+1)*m]))])
        rows = self.matrix(2)
        shifts = []
        at = 0
        for t, k in lengths:
            require(type(k) is int and k >= 0, 'negative shift length')
            shifts.append([t, rows[at:at+k]])
            at += k
        require(at == len(rows), 'shift lengths')
        return [key, pure, policy, shifts, self.matrix(3), self.matrix(5),
                self.matrix(6), self.matrix(2, delta=True), *extra]


def encode(name, kind, obj):
    # Raw JSON is an escape route for newly introduced document layouts.
    c = Columns()
    try:
        if kind == 'D':
            meta = c.strategy(obj)
        elif kind == 'M':
            require(len(obj) == 6 and obj[0] == 'h1', 'matching version')
            meta = obj[:5]
            c.matrix(obj[-1], 4)
        elif kind == 'P':
            require(len(obj) == 2, 'pair shape')
            meta = obj[:1]
            c.matrix(obj[-1], 2, delta=True)
        else:
            meta = None
    except (KeyError, ValueError, TypeError, IndexError, OverflowError):
        meta = None
        kind = 'J'
    if kind in ('J', 'V'):
        raw = obj if kind == 'V' else text(obj)
    else:
        raw = c.out
    return prefix(text([name, kind, meta])) + raw


def decode(buf):
    control, raw = take(buf)
    name, kind, meta = json.loads(bytes(control))
    if kind in ('J', 'V'):
        return name, kind, bytes(raw)
    reader = Reader(raw)
    if kind == 'D':
        doc = reader.strategy(meta)
    elif kind == 'M':
        doc = [*meta, reader.matrix(4)]
    elif kind == 'P':
        doc = [*meta, reader.matrix(2, delta=True)]
    else:
        raise ValueError(('unknown transform', kind))
    require(not reader.raw, 'unconsumed column data')
    return name, kind, text(doc)


def safe_path(roots, name):
    parts = name.split('/')
    require(len(parts) >= 2 and parts[0] in roots and
            all(re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*', p) for p in parts[1:])
            and parts[-1].endswith(('.gz', '.json', '.pin', '.verified')), ('path', name))
    root = roots[parts[0]]
    out = root.joinpath(*parts[1:])
    require(out.resolve().is_relative_to(root), ('escaping path', name))
    return out


def read_json(p):
    if p.suffix == '.gz':
        with gzip.open(p, 'rb') as f:
            return json.load(f)
    return json.loads(p.read_bytes())


def selection(bank):
    """Take one immutable, logical snapshot. Repeated indices keep their original position."""
    by_task = {}
    duplicates = 0
    require(len(set(bank.groves)) == len(bank.groves), 'duplicate task')
    for name in bank.groves:
        require(re.fullmatch(r'[A-Za-z0-9_]+', name), ('task', name))
        seen = {}
        for line in bank.result_lines(bank.store/'rigid'/(name+'.verified')):
            row = json.loads(line)
            i, key, up, g, reps, debit, *tails = row
            require(type(i) is int and i >= 0 and len(tails) <= 1 and
                    type(g) is str and g and not g.endswith('_'), ('verified row', name, i))
            if i in seen:
                prior = seen[i]
                require((key, tails) == (prior[1], prior[6:]), ('domain change', name, i))
                duplicates += 1
            seen[i] = row
        by_task[name] = seen
    print('tasks', len(by_task), 'unique', sum(map(len, by_task.values())),
          'superseded rows', duplicates, flush=True)
    return by_task


def anchors(g):
    if '@' not in g:
        return
    for a in g.split('@', 1)[1].split('_'):
        tag, i = a.rsplit('.', 1)
        yield tag, int(i)


def category(row):
    grid = row[3]
    if '@' in grid:
        return 'anchor'
    if grid[-1] in MATCH_SUFFIX:
        return 'match' + grid[-1]
    if grid.endswith('!'):
        return 'tree'
    return ('pair' if grid.endswith('+') else 'plain') + ('-tail' if len(row) > 6 else '')


def logical_names(task, row):
    i, _, _, grid, *_ = row
    def path(ext):
        return f'store/rigid/{task}{ext}_{i}.gz'
    yield path(''), 'D', row
    if grid[-1] in MATCH_SUFFIX:
        yield path('.match'), 'M', None
    elif grid.endswith('!'):
        yield path('.pair'), 'P', None
        yield path('.tree'), 'J', None
    elif grid.endswith('+'):
        yield path('.pair'), 'P', None


def extras(bank, selected):
    refs = {(tag, i) for rows in selected.values() for r in rows.values() for tag, i in anchors(r[3])}
    missing = [(t, i) for t, i in sorted(refs) if i not in selected.get(t, {})]
    print('anchor references', len(refs), 'additional documents', len(missing), flush=True)
    for task, i in missing:
        yield f'store/rigid/{task}_{i}.gz', 'D', None


def fixed(bank):
    # The legacy direct frontier reads *all* doc[0] and doc[1] before it prunes.
    names = {}
    for n in bank.direct:
        names['graphs/'+n+'.json'] = 'D'
    for p in bank.pin_groups:
        key, rows = read_json(HERE/(p+'.pin'))
        names['graphs/'+p+'.pin'] = 'J'
        for n, how, grid, reps, spec, up in rows:
            names['store/rigid/'+n+'.gz' if n.startswith('pin/') else 'graphs/'+n+'.json'] = 'D'
            require(how in ('n', 'p', 'j') and '@' not in grid, ('pin strategy', p, how, grid))
            if how == 'p':
                names['store/'+n+'.hint.gz'] = 'J'
            if how == 'j':
                names['store/'+n+'.joint.gz'] = 'P'
    for name, kind in names.items():
        yield name, kind, None


def verified(selected):
    for name, rows in selected.items():
        raw = b''.join(text(row) + b'\n' for row in rows.values())
        yield f'store/rigid/{name}.verified', 'V', raw


def members(selected):
    for task, rows in selected.items():
        for row in rows.values():
            yield from logical_names(task, row)


def load_member(roots, name, kind, payload):
    if kind == 'V':
        return payload, len(payload)
    path = safe_path(roots, name)
    obj = read_json(path)
    if kind == 'D' and payload is not None:
        require(len(obj) in (8, 9) and obj[0] == payload[1] and
                obj[1] == [] and obj[8:] == payload[6:], ('strategy domain', name))
    return obj, path.stat().st_size


class Writer:
    def __init__(self, path, level=3, part_mib=0, block_mib=12):
        self.base, self.level = Path(path), level
        self.limit, self.block = part_mib*MIB, block_mib*MIB
        require(0 <= level <= 6 and 1 <= block_mib <= 48, 'level 0..6 and block 1..48 MiB')
        require(part_mib == 0 or part_mib >= block_mib+2, 'part too small')
        self.total = self.parts = self.files = self.source = 0
        self.stats = Counter()
        self.f = None
        self.open_next()

    def open_next(self):
        if self.f is not None:
            self.f.write(PAIR.pack(0, 1))
            self.f.close()
            self.total += 8
        self.parts += 1
        dest = Path(str(self.base)+f'.part{self.parts:04d}') if self.limit else self.base
        self.f = dest.open('xb')
        self.f.write(MAGIC + WORD.pack(self.parts))
        self.total += len(MAGIC)+4
        print('archive', dest, flush=True)

    def frame(self, group):
        plain = b''.join(prefix(r) for _, r in sorted(group, key=lambda item: item[0]))
        require(0 < len(plain) <= MAX_FRAME, 'frame too large')
        compressed = lzma.compress(plain, preset=self.level)
        if self.limit and self.f.tell()+16+len(compressed) > self.limit:
            require(len(compressed)+32 <= self.limit, 'increase --part-mib')
            self.open_next()
        self.f.write(PAIR.pack(len(plain), len(compressed)))
        self.f.write(compressed)
        self.total += 8+len(compressed)

    def add(self, roots, items, check=False):
        group, size = [], 0
        start_in, start_out = self.source, self.total
        for name, kind, payload in items:
            obj, n = load_member(roots, name, kind, payload)
            coded = encode(name, kind, obj)
            if check:
                key, _, restored = decode(memoryview(coded))
                require(key == name and restored == (obj if kind == 'V' else text(obj)),
                        ('round trip', name))
            self.source += n
            self.files += 1
            self.stats[kind] += 1
            if group and size+len(coded)+4 > self.block:
                self.frame(group)
                group, size = [], 0
            group.append((kind, coded))
            size += len(coded)+4
            if self.files % 500 == 0:
                print('members', self.files, 'source MiB', round(self.source/MIB, 2),
                      'archive MiB', round(self.total/MIB, 2), flush=True)
        if group:
            self.frame(group)
        return self.source-start_in, self.total-start_out

    def finish(self):
        self.f.write(PAIR.pack(0, 0))
        self.f.close()
        self.total += 8
        print('members', self.files, dict(self.stats), 'source', self.source,
              'archive', self.total, 'parts', self.parts, flush=True)


def exact(f, n):
    b = f.read(n)
    require(len(b) == n, 'truncated archive')
    return b


def frames(first):
    path = Path(first)
    for part in range(1, 10001):
        with path.open('rb') as f:
            require(exact(f, len(MAGIC)+4) == MAGIC+WORD.pack(part), ('archive header', path))
            while True:
                size, packed = PAIR.unpack(exact(f, 8))
                if size == 0:
                    require(packed in (0, 1) and not f.read(1), 'bad volume end')
                    if not packed:
                        return
                    break
                require(size <= MAX_FRAME and 0 < packed <= MAX_FRAME+MIB, 'bad frame dimensions')
                decoder = lzma.LZMADecompressor(memlimit=160*MIB)
                data = decoder.decompress(exact(f, packed), max_length=size+1)
                require(decoder.eof and not decoder.unused_data and len(data) == size, 'bad frame')
                buf = memoryview(data)
                while buf:
                    record, buf = take(buf)
                    yield decode(record)
        require(str(first).endswith('.part0001'), 'open the first part')
        path = Path(str(first)[:-4]+f'{part+1:04d}')
    raise ValueError('too many parts')


def unpack(first, roots, level=2):
    n = 0
    for name, kind, doc in frames(first):
        p = safe_path(roots, name)
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open('xb') as out:
            if p.suffix == '.gz':
                with gzip.GzipFile(filename='', mode='wb', fileobj=out, compresslevel=level, mtime=0) as z:
                    z.write(doc)
            else:
                out.write(doc)
        n += 1
    print('unpacked', n, flush=True)


def sample_groups(allrows, count):
    strata = defaultdict(list)
    for name, rows in allrows.items():
        for r in rows.values():
            strata[category(r)].append((name, r))
    require(len(strata) <= count <= sum(map(len, strata.values())), 'sample count out of range')
    sizes = {g: 1 for g in strata}
    for _ in range(count-len(strata)):
        g = max((k for k in sizes if sizes[k] < len(strata[k])), key=lambda k: len(strata[k])/(sizes[k]+1))
        sizes[g] += 1
    for g, rows in strata.items():
        n = sizes[g]
        chosen = defaultdict(dict)
        for j in range(n):
            name, row = rows[((2*j+1)*len(rows))//(2*n)]
            chosen[name][row[0]] = row
        yield g, len(rows), n, chosen


def sample(bank, roots, rows, args):
    groups = list(sample_groups(rows, args.count))
    selection = defaultdict(dict)
    for _, _, _, by in groups:
        for t, z in by.items():
            selection[t].update(z)
    with tempfile.TemporaryDirectory(dir=HERE, prefix='eg273-sample-') as td:
        path = Path(td)/'sample.eg'
        out = Writer(path, args.level, args.part_mib, args.block_mib)
        estimate_in = estimate_out = 0
        sample_in = sample_out = 0
        for label, total, n, chosen in groups:
            a, b = out.add(roots, members(chosen))
            estimate_in += total*a/n
            estimate_out += total*b/n
            sample_in += a
            sample_out += b
            print(label, 'n', n, '/', total, 'bytes', a, '=>', b,
                  'ids', ' '.join(f'{k}.{i}' for k, sub in chosen.items() for i in sub))
        print('sample grove bytes', sample_in, '=>', sample_out, flush=True)
        a, b = out.add(roots, fixed(bank))
        print('direct and pins', a, '=>', b)
        estimate_in += a
        estimate_out += b
        extra = list(extras(bank, selection))
        out.add(roots, extra)
        out.add(roots, verified(selection))
        out.finish()
        # Account for any anchors missing even in the full bank. Normalize JSONL exactly once.
        absent = list(extras(bank, rows))
        overhead = sum(len(b) for _, _, b in verified(rows))
        overhead += sum(safe_path(roots, name).stat().st_size for name, _, _ in absent)
        print('estimate incl. uncompressed index allowance', overhead,
              'source', round(estimate_in+overhead), 'archive', round(estimate_out+overhead))
        restored = {'graphs': Path(td)/'graphs', 'store': Path(td)/'store'}
        unpack(str(path)+'.part0001' if args.part_mib else path, restored)
        checked = 0
        for collection in (members(selection), fixed(bank), extra, verified(selection)):
            for name, kind, payload in collection:
                lhs, _ = load_member(roots, name, kind, payload)
                p = safe_path(restored, name)
                if kind == 'V':
                    require(p.read_bytes() == lhs, ('logical index', name))
                else:
                    require(text(read_json(p)) == text(lhs), ('mathematical content', name))
                checked += 1
        require(checked == out.files, 'missing members')
        print('mathematical JSON round trips checked', checked)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='mode', required=True)
    for mode in ('sample', 'pack'):
        p = subs.add_parser(mode)
        p.add_argument('--level', type=int, default=3)
        p.add_argument('--block-mib', type=int, default=12)
        p.add_argument('--part-mib', type=int, default=0)
        if mode == 'sample':
            p.add_argument('--count', type=int, default=30)
        else:
            p.add_argument('archive', type=Path)
            p.add_argument('--check-records', action='store_true')
    p = subs.add_parser('unpack')
    p.add_argument('archive', type=Path)
    p.add_argument('dest', type=Path)
    p.add_argument('--graphs-dir', type=Path)
    p.add_argument('--store-dir', type=Path)
    p.add_argument('--gzip-level', default=2, type=int, choices=range(10))
    args = parser.parse_args()
    if args.mode == 'unpack':
        dest = args.dest.resolve()
        roots = {'graphs': (args.graphs_dir or dest/'graphs').resolve(),
                 'store': (args.store_dir or dest/'store').resolve()}
        require(roots['graphs'] != roots['store'], 'choose distinct roots')
        return unpack(args.archive, roots, args.gzip_level)
    sys.path.insert(0, str(HERE))
    import status273 as bank
    roots = {'graphs': HERE, 'store': bank.store.resolve()}
    rows = selection(bank)
    if args.mode == 'sample':
        return sample(bank, roots, rows, args)
    archive = Writer(args.archive, args.level, args.part_mib, args.block_mib)
    try:
        for group in (verified(rows), fixed(bank), extras(bank, rows), members(rows)):
            archive.add(roots, group, args.check_records)
        archive.finish()
    finally:
        archive.f.close()


if __name__ == '__main__':
    start = time.monotonic()
    main()
    print('seconds', round(time.monotonic()-start, 2), flush=True)
