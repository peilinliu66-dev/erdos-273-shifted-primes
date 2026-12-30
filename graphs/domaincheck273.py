"""Check transfer dependencies without promoting an ancestor's restricted result.

By default read just the transfer graph, direct / pin descriptors and registered
.verified domains. --witnesses also checks the chosen shallow strategy formats.
The separate --schedule check uses the job descriptors, predecessor .open files,
and headers only. Run from graphs/. No arithmetic result is inferred.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from functools import cache
from math import gcd
from pathlib import Path
import gzip
import json
import os
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import status273 as bank

B = (4, 6, 12, 16, 18, 36, 72)
S = (10, 22, 28, 30, 40, 42, 60, 66, 88, 112, 126, 180, 198, 240, 336, 396, 1008)
D = tuple(gcd(m, 144) for m in S)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def valid(key):
    return (2 <= len(key) <= 1 + len(S) and type(key[0]) is int and 0 <= key[0] < 303
            and all(type(a) is int and 0 <= a < d for a, d in zip(key[1:], D)))


@cache
def starts():
    lines = Path('../headchoices273.txt').read_text().splitlines()
    return tuple(tuple(map(int, line.split())) for line in lines)


@cache
def options(h, d):
    return sorted({t % d for t in range(144)
                   if all(t % m != a for m, a in zip(B, starts()[h]))})


def children(key):
    # Compute the two common-prefix lengths independently (up to a power).
    h = key[0]
    d = D[len(key)-1]
    old = tuple(zip(B + D, starts()[h] + key[1:]))
    seen = set()
    for a in options(h, d):
        sig = (a % 2, tuple((gcd(16, d, m, a-b), gcd(9, d, m, a-b))
                            for m, b in old if (a-b) % 2 == 0))
        if sig not in seen:
            seen.add(sig)
            yield key + (a,)


def domains():
    # Drop unreplayed direct descendants, as in direct273.frontier().
    pins = [tuple(json.loads(Path(n+'.pin').read_text())[0]) for n in bank.pin_groups]
    direct = []
    for n in bank.direct:
        raw = json.loads(Path(n+'.json').read_text())
        require(len(raw) == 8 and raw[1] == [], ('direct format', n))
        direct.append(tuple(raw[0]))
    for k in pins:
        require(valid(k), ('pin', k))
        yield k, k, 'pin', 'pin'
    for k in direct:
        require(valid(k), ('direct', k))
        if any(k[:len(p)] == p for p in pins):
            continue
        if any(len(p) < len(k) and k[:len(p)] == p for p in direct):
            continue
        yield k, k, 'direct', 'direct'
    widths = Counter()
    duplicates = 0
    for name in bank.groves:
        seen = {}
        for line in bank.result_lines(bank.store / 'rigid' / (name + '.verified')):
            i, key, up, grid, reps, debit, *extra = json.loads(line)
            require(type(i) is int and len(extra) <= 1 and valid(key), (name, i))
            if i in seen:
                require(seen[i][:2] == (key, extra), ('changed domain', name, i))
                duplicates += 1
            seen[i] = key, extra, grid
        for i, (key, extra, grid) in seen.items():
            k = tuple(key)
            tag = f'{name}.{i}/{grid}'
            if not extra:
                widths[0] += 1
                yield k, k, 'unrestricted', tag
                continue
            tails = extra[0]
            require(type(tails) is list and tails and type(tails[0]) is list and tails[0],
                    ('empty bundle', name, i))
            width = len(tails[0])
            widths[width] += 1
            for tail in tails:
                require(type(tail) is list and len(tail) == width and valid(key + tail),
                        ('tail', name, i, tail))
                yield k, k + tuple(tail), 'restricted', tag
    print('Distinct grove records by extension length:', dict(sorted(widths.items())))
    print('Additional rows with identical index and domain:', duplicates)


def first_missing(key, terminals):
    """A terminal is acceptable exactly at its node. Do not use strict ancestors."""
    i = bisect_left(terminals, key)
    if i == len(terminals) or terminals[i][:len(key)] != key:
        return key
    if terminals[i] == key:
        return None
    require(len(key) <= len(S), ('spurious descendants', key))
    generated = False
    for child in children(key):
        generated = True
        missing = first_missing(child, terminals)
        if missing is not None:
            return missing
    require(generated, ('empty branching', key))
    return None


def check_witnesses(needed):
    """Verify the restricted class of shallow witnesses used in the appendix."""
    candidates = defaultdict(set)
    for b, kept, tag, moduli in needed:
        require(moduli and set(moduli) <= {66, 88, 112}, ('other promotion', b, tag))
        candidates[tag].add((b, moduli))
    counts = Counter()
    for name, opts in candidates.items():
        source, grid = name.rsplit('/', 1)
        task, i = source.rsplit('.', 1)
        require(grid in {'band12', 'band96', 'band96+', 'grid96+', 'grid12'}, ('grid', name))
        with gzip.open(bank.store/'rigid'/(task+'_'+i+'.gz')) as f:
            doc = json.load(f)
        require(len(doc) in (8, 9) and doc[1] == [] and doc[2], ('format', name))
        root = tuple(doc[0])
        require(all(len(row[3]) == 5 for row in doc[2]), ('axis order', name))
        for k, mods in opts:
            require(root == k[:len(root)] and mods == S[len(root)-1:len(k)-1],
                    ('coordinate start', name, k))
            if len(doc) == 9:
                require(list(k[len(root):]) in doc[8], ('extension', name, k))
            require(all(all(row[-1].count(z) == 1 for z in mods) for row in doc[2]),
                    ('priority', name, mods))
        counts[grid] += 1
    print('Shallow witnesses with ordinary five-axis policies:', len(candidates), dict(counts))


def check_schedule():
    """Detect early loop exits and compare replay jobs to structural readers."""
    import coverindex273
    import replay273
    require(Path(os.environ.get('E273_TMP', bank.store)).resolve() == bank.store.resolve()
            and bank.store.is_dir(), 'different certificate roots')
    require(B == tuple(coverindex273.B) and S == tuple(coverindex273.S), 'order')
    expected = Counter((n, d) for n, a, b in coverindex273.segments() for d in range(a, b+1))
    actual = Counter()
    modes = Counter()
    @cache
    def counts(src, d):
        with (bank.store / f'{src}.{d}.open').open('rb') as f:
            return Counter(int(line.split(None, 1)[0]) for line in f if line.strip())
    def add(name, d, src=None):
        with gzip.open(bank.store/f'{name}.{d}.cert.gz', 'rb') as f:
            cfg = json.loads(f.readline())
        require(cfg.get('d', d) == d, ('header depth', name, d))
        if src is not None:
            require(cfg['src'] == src, ('table', name, cfg['src'], src))
        modes[cfg.get('binary', 'front303')] += 1
        actual[name, d] += 1
    for section, cmd in replay273.schedule():
        if section not in ('initial', 'dense'):
            continue
        script, action, *args = cmd
        require(action == 'replay', ('action', cmd))
        if script == 'mixed273.py':
            require(args[:3] == ['mixrt', 'right', '3'], ('initial', cmd))
            for d in range(4):
                require(not d or counts('allfirst', d-1), ('early stop', 'allfirst', d))
                add('allfirst', d)
            for d in range(4, int(args[3])+1):
                require(counts('mixrt', d-1), ('early stop', 'mixrt', d))
                add('mixrt', d)
            continue
        prev, name, src, d0, stop, *more = args
        d0, stop = int(d0), int(stop)
        c = counts(prev, d0)
        if script == 'sub273.py':
            lo, hi = map(int, more[:2])
            nonempty = any(lo <= v < hi for v in c.values())
        else:
            require(script in ('broad273.py', 'poolrun273.py', 'mixrun273.py'), ('job', cmd))
            lo = int(more[more.index('--r0')+1]) if '--r0' in more else 0
            hi = int(more[more.index('--r1')+1]) if '--r1' in more else 303
            nonempty = any(lo <= h < hi for h in c)
        require(nonempty, ('empty selected range', cmd))
        first = d0 + ('--same' not in more)
        for d in range(first, stop+1):
            require(d == first or counts(name, d-1), ('early stop', name, d))
            add(name, d, None if script == 'broad273.py' else src)
    require(actual == expected and all(v == 1 for v in actual.values()), ('jobs', actual - expected, expected - actual))
    print('Scheduled certificate files with nonempty predecessors:', len(actual), dict(modes))


def main():
    if '--schedule' in sys.argv:
        return check_schedule()
    with gzip.open(bank.store / 'front33.moves.gz', 'rt', encoding='ascii') as f:
        edges = json.load(f)
    sources = set()
    targets = defaultdict(list)
    depth = {}
    for a, b, _ in edges:
        a, b = tuple(a), tuple(b)
        require(valid(a) and valid(b) and a[0] == b[0] and len(a) == len(b)
                and a not in sources, ('edge', a, b))
        h = a[0]
        require(depth.setdefault(h, len(a)) == len(a), ('mixed depths', h))
        sources.add(a)
        targets[b].append(a)
    require(sources.isdisjoint(targets), 'transfer chain')
    print('Transfers:', len(edges), 'distinct targets:', len(targets))
    all_end = defaultdict(set)
    safe_end = defaultdict(set)
    shallow = defaultdict(list)
    target_prefixes = {b[:i] for b in targets for i in range(2, len(b)+1)}
    for root, end, kind, tag in domains():
        h = root[0]
        if h not in depth:
            continue
        all_end[h].add(end)
        if len(root) >= depth[h]:
            safe_end[h].add(end)
        elif end[:depth[h]] in targets or end in target_prefixes:
            shallow[end].append((root, kind, tag))
    safe = {h: sorted(rows) for h, rows in safe_end.items()}
    broad = {h: sorted(rows) for h, rows in all_end.items()}
    counts = Counter()
    by_head = Counter()
    essential = Counter()
    cert_types = Counter()
    needed = []
    def covered(key):
        return (any(key[:j] in all_end[key[0]] for j in range(2, len(key)))
                or first_missing(key, broad.get(key[0], [])) is None)
    for b, group in sorted(targets.items()):
        h = b[0]
        missing = first_missing(b, safe.get(h, []))
        if missing is None:
            category = 'proved using only starts at or below the target'
        else:
            if covered(b):
                category = 'would need a shallower certificate'
                by_head[h] += len(group)
                kept = [a for a in group if not covered(a)]
                if kept:
                    essential[h] += len(kept)
                    witnesses = [x for i in range(2, len(b)+1) for x in shallow.get(b[:i], [])]
                    if witnesses:
                        root, kind, tag = max(witnesses, key=lambda v: len(v[0]))
                        moduli = S[len(root)-1:len(b)-1]
                    else:
                        kind, tag, moduli = 'descendants', '', ()
                    cert_types[kind, moduli] += len(kept)
                    needed.append((b, kept, tag, moduli))
            else:
                category = 'not used'
        counts[category, 'targets'] += 1
        counts[category, 'sources'] += len(group)
    print('Classification:', dict(counts))
    print('Sources requiring additional justification by head:', dict(by_head))
    print('Excluding independently covered sources:', sum(essential.values()),
          'sources', len(needed), 'targets', dict(essential))
    print('Proof type and projected moduli for these sources:', dict(cert_types))
    if '--witnesses' in sys.argv:
        require(not counts['not used', 'targets'], 'transfer targets absent from the replayed subset')
        check_witnesses(needed)
    if '--details' in sys.argv:
        for b, kept, tag, moduli in needed:
            print(json.dumps([b, kept, tag, moduli], separators=(',', ':')))
    if '--csv' in sys.argv:
        import csv
        def fmt(v):
            return ' '.join(map(str, v))
        with Path('E273-传递域清单.csv').open('w', newline='', encoding='utf-8-sig') as f:
            writer = csv.writer(f)
            writer.writerow(['起点', '源前缀含起点', '目标前缀含起点', '目标所用浅层证书示例', '需逐点放宽的模数'])
            for b, kept, tag, moduli in needed:
                for a in kept:
                    writer.writerow([a[0], fmt(a), fmt(b), tag, fmt(moduli)])
    if '--strict' in sys.argv:
        require(not by_head, 'some transfers rely on a shallower certificate')


if __name__ == '__main__':
    main()
