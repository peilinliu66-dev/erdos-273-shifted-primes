#!/usr/bin/env python3
"""Regenerate or check the four middle-prime tables for Erdős 273.

    python3 classical/rebuild_mid_front.py
    python3 classical/rebuild_mid_front.py --build /tmp/middle-front
    python3 classical/rebuild_mid_front.py --check /tmp/middle-front/classical

The default checks integer endpoints from published inputs. The --build
option also runs the C++ generators in an empty working directory. The
--check option reuses generated outputs. See E273-中段前四段技术附录.md.
"""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd
import os
from pathlib import Path
import shutil
import subprocess

SOURCE = Path(__file__).resolve().parent
PARTS = ('block', 'A', 'B', 'C')
KEYS = list(product(range(1, 5), range(3), range(2), range(2), range(2)))
SIZE = 10 ** 18
LIMITS = (300000000, 2400000000, 24000000000, 100000000000)
SIEVES = (2000000, 760000, 235000)
COUNTS = (7558882, 30093658, 174631272, 396951622)
PHASES = (1000000000, 250000000, 50000000, 15000000, 3200000)
PRIMES = (2, 3, 5, 7, 11)
CAPS = (4, 2, 1, 1, 1)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ceil(a, b):
    return -(-a // b)


def rows(path):
    return [tuple(map(int, line.split())) for line in
            path.read_text(encoding='utf-8-sig').splitlines() if line.strip()]


def name(part):
    return ('block' if part == 'block' else 'upper' + part) + 'Mask'


def build(folder, parts):
    target = folder.resolve()
    require(not target.exists() or not any(target.iterdir()),
            'Choose an empty directory for --build')
    out = target / 'classical'
    out.mkdir(parents=True)
    for f in ('screen273.hpp', 'upper273.cpp', 'blocks273.cpp'):
        shutil.copyfile(SOURCE.parent / f, target / f)
    for f in ('mid.params', 'mid_base.cpp', 'upper_masks.cpp', 'block_masks.cpp',
              'phase_abc.cpp', 'phase_alpha.cpp', 'phase_screen.cpp'):
        shutil.copyfile(SOURCE / f, out / f)

    # Add only an integer diagnostic to the local copy. Leave stderr unchanged.
    path = out / 'upper_masks.cpp'
    text = path.read_text(encoding='utf-8')
    marker = '    maskreport();'
    require(text.count(marker) == 1, 'unexpected upper_masks.cpp')
    diagnostic = (
        '    { std::ofstream raw(std::string("upper")+argv[1][0]+"Mask.mass");\n'
        '      raw << A.full << " " << A.bin.amount << " " << A.used << std::endl;\n'
        '      assert(raw); }\n'
    )
    path.write_text(text.replace(marker, diagnostic + marker), encoding='utf-8')
    launch = ['wsl.exe', '--exec'] if os.name == 'nt' else []

    def compile_cpp(stem):
        subprocess.run(launch + ['g++', '-O3', '-std=c++17', '-march=native',
                                 '-fno-fast-math', '-ffp-contract=off',
                                 stem + '.cpp', '-o', stem], cwd=out, check=True)

    def run(stem, result, *args):
        print('Generating', result, flush=True)
        with (out / (result + '.txt')).open('wb') as dst, \
                (out / (result + '.log')).open('wb') as log:
            subprocess.run(launch + ['./' + stem, *args], cwd=out,
                           stdout=dst, stderr=log, check=True)

    if 'block' in parts:
        for stem, result in (('block_masks', 'blockMask'), ('phase_alpha', 'phase_alpha'),
                             ('phase_screen', 'phase_screen')):
            compile_cpp(stem)
            run(stem, result)
    if any(p in parts for p in 'ABC'):
        compile_cpp('phase_abc')
        run('phase_abc', 'phase_abc')
        compile_cpp('upper_masks')
        for p in parts:
            if p != 'block':
                run('upper_masks', name(p), p)
    return out


def enumerate_smooth(axis=0, x=2, d=1, coords=()):
    """Enumerate low ranks directly. x starts at 2, so d counts even divisors."""
    if axis == len(PRIMES):
        yield x, d, coords
        return
    p = PRIMES[axis]
    e = 0
    while x <= 10 ** 12:
        c = min(CAPS[axis], e + (p == 2))
        yield from enumerate_smooth(axis + 1, x, d * (e + 1), coords + (c,))
        x *= p
        e += 1


def joint_moment(coords, mask):
    value = Fraction(1)
    for i, (p, c, cap) in enumerate(zip(PRIMES, coords, CAPS)):
        if i < 2:
            positive = bool(mask & (1 << i))
            probability = Fraction(1 if positive else p - 1, p)
            if c == cap:
                probability /= p ** c
                mean = c + (Fraction(p, p - 1) if positive else 0)
            else:
                probability *= Fraction(p - 1, p ** (1 + c))
                mean = c
        else:
            probability = Fraction(1 if c else p - 1, p)
            mean = Fraction(p, p - 1) if c else 0
        value *= probability * (mean + (p != 2))
    return value


class Grid:
    def __init__(self):
        self.low = sorted(enumerate_smooth())
        require(len(self.low) == 39969, 'unexpected low rank count')
        self.moments = [joint_moment(c, m) for m in range(4) for c in KEYS]
        require(sum(self.moments) == Fraction(77, 32), 'total moment')
        index = {x: i for i, (x, _, _) in enumerate(self.low)}
        self.by_prime = [(i, index[x // p]) for p in PRIMES
                         for i, (x, _, _) in enumerate(self.low) if x % (2 * p) == 0]
        self.by_size = sorted(self.by_prime)
        self.cell = {key: i for i, key in enumerate(KEYS)}

    def gap(self, weights, limit):
        count = len(self.low)
        require(len(weights) <= count, 'too many weights')
        total = list(weights) + [0] * (count - len(weights))
        for i, j in self.by_prime:
            total[i] += total[j]
        best = [z if x <= limit else 0 for z, (x, _, _) in zip(total, self.low)]
        for i, j in self.by_size:
            best[i] = max(best[i], best[j])
        diff = [a - b for a, b in zip(total, best)]
        require(min(diff) >= 0, 'divisor extension')
        return diff

    def terms(self, scale, gap):
        d0 = [ceil(scale * v.numerator, v.denominator) for v in self.moments]
        d1 = [0] * 384
        supports = [0] * 384
        costs = [0] * 384
        for (x, d, c), g in zip(self.low, gap):
            cell = self.cell[c]
            for m in range(4):
                if x % 16 == 0 and (x % 32 == 0) != bool(m & 1):
                    continue
                if x % 9 == 0 and (x % 27 == 0) != bool(m & 2):
                    continue
                w2 = 2 if x % 16 == 0 else 1
                w3 = 3 if x % 9 == 0 else 1 if m & 2 else 2
                z = scale * 16 * w2 * w3
                pos = m * 96 + cell
                d1[pos] += d * (z // (462 * x))
                supports[pos] += d
                costs[pos] += ceil(z, 462 * x) * g
        require(all(t >= n >= 0 for t, n in zip(d0, d1)), 'moment ordering')
        return list(zip(d0, d1, supports, costs))


def aux_rows(aux, table):
    data = rows(aux / table)
    if aux != SOURCE:
        require(data == rows(SOURCE / table), (table, 'auxiliary values'))
    return data


def block_inputs(grid, aux):
    unit = 1 << 54
    head, *a = aux_rows(aux, 'phase_alpha.txt')
    check, *b = aux_rows(aux, 'phase_screen.txt')
    require(head == (unit, LIMITS[0], 320, COUNTS[0]), 'block header')
    require(check == head[:3] + (5,) and len(a) == len(b) == 5, 'phase header')
    gap = [0] * len(grid.low)
    mass = 0
    for limit, linear, screened in zip(PHASES, a, b):
        h, weight, threshold, beta, *values = screened
        require(h == limit and linear[:3] == screened[:3], 'terminal tier')
        require(len(linear) == 1158 and min(linear[3:]) >= 0, 'residues')
        require(len(values) == sum(x <= h for x, _, _ in grid.low), 'smooth cutoff')
        require(0 <= min(values) <= max(values) <= beta <= sum(linear[3:]) <= weight,
                'terminal tier weights')
        diff = grid.gap(values, h)
        gap = [old + min(threshold, new) for old, new in zip(gap, diff)]
        mass += weight
    return unit, 1 << 60, mass, mass, mass, gap


def raw_weights(out, tag):
    f = out / (tag + '.mass')
    if f.exists():
        (triple,) = rows(f)
        return triple
    # Alternative diagnostic for an unmerged run with raw values on stderr.
    log = (out / (tag + '.log')).read_text(encoding='utf-8-sig').splitlines()
    (line,) = [s for s in log if s.startswith('integer_weights ')]
    return tuple(map(int, line.split()[1:]))


def abc_inputs(grid, part, out, aux):
    unit = 1 << 58
    k = PARTS.index(part)
    tag = name(part)
    h, stop, count, mass, *w = aux_rows(aux, 'phase_abc.txt')[k - 1]
    require((h, stop, count) == (LIMITS[k - 1], LIMITS[k], COUNTS[k]), 'ABC interval')
    require(len(w) == 1155 and min(w) >= 0 and sum(w) == mass, 'ABC residues')
    a, b, n = raw_weights(out, tag)
    require((a, n) == (mass, count), (part, 'integer mass or count'))
    record = SOURCE / (tag + '.mass')
    if out != SOURCE and record.exists():
        require(rows(record) == [(a, b, n)], (part, 'integer weights'))
    log = (SOURCE / (tag + '.log')).read_text(encoding='utf-8-sig').splitlines()
    require(log[-3].startswith(f'Rows {count} / {count} ') and
            log[-2].startswith('mass='), (part, 'published run information'))
    rounded = Fraction(log[-2].split()[0].split('=')[1])
    bstar = (rounded - Fraction(1, 10**9)) * unit // 1
    require(0 < bstar <= b <= a, (part, 'b* must not exceed b'))
    require(abs(rounded - Fraction(b, unit)) < Fraction(1, 10**10), (part, 'mass precision'))
    active = [(r, v) for r, v in enumerate(w) if v]
    lut = [sum(v for r, v in active if gcd(1 + r * u, 1155) == 1) for u in range(1155)]
    gap = grid.gap([lut[x % 1155] for x, _, _ in grid.low], SIEVES[k - 1])
    return unit, unit, a, b, bstar, gap


def check_part(grid, part, out, aux, detail):
    tag = name(part)
    header, *upper = rows(out / (tag + '.txt'))
    if out != SOURCE:
        require([header, *upper] == rows(SOURCE / (tag + '.txt')), (part, 'upper cells'))
    lowername = tag + ('LowerS.txt' if part == 'block' else 'Lower.txt')
    low_header, *lower = rows(SOURCE / lowername)
    k = PARTS.index(part)
    if part == 'block':
        expected = (SIZE, LIMITS[0], 1155, 320, 0)
        params = block_inputs(grid, aux)
    else:
        expected = (SIZE, LIMITS[k - 1], LIMITS[k], 1, 0)
        params = abc_inputs(grid, part, out, aux)
    require(header == low_header == expected, (part, 'published headers'))
    require(len(lower) == len(upper) == 384, (part, 'cell count'))
    unit, scale, a, b, bstar, gap = params
    delta = []
    for i, (d0, d1, n, cost) in enumerate(grid.terms(scale, gap)):
        for row in (upper[i], lower[i]):
            require(len(row) == 7 and row[:5] == KEYS[i % 96] and row[6] == 0,
                    (part, i, 'cell coordinates'))
        s = upper[i][5]
        published = lower[i][5]

        def endpoint(t):
            # Keep the original s, computed with b. Only the correction changes.
            raw = unit + a * d0 - t * d1 + a * n + cost
            return max(0, s - 1 - ceil(SIZE * raw, unit * scale))

        old, precise = endpoint(bstar), endpoint(b)
        require(0 <= published == old <= precise <= s, (part, i, published, old, precise, s))
        delta.append(precise - old)
        if detail:
            print(part, i // 96, *KEYS[i % 96], s, d1, published, precise, precise - old)
    print(part, 'cells', len(delta), 'a', a, 'b', b, 'b*', bstar,
          'strict', sum(z > 0 for z in delta), 'min', min(delta),
          'max', max(delta), 'sum', sum(delta), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--build', type=Path, help='generate in an empty working directory')
    group.add_argument('--check', type=Path, help='directory containing regenerated tables')
    parser.add_argument('--parts', choices=PARTS, nargs='+')
    parser.add_argument('--aux', type=Path, help='use separately generated phase tables')
    parser.add_argument('--detail', action='store_true', help='also show every cell')
    args = parser.parse_args()
    if args.parts is None:
        args.parts = PARTS if (args.build or args.check) else ('block', 'A')
    if args.build:
        require(not args.aux, 'do not override freshly generated phase tables')
        out = build(args.build, args.parts)
    else:
        out = args.check.resolve() if args.check else SOURCE
    aux = args.aux.resolve() if args.aux else out
    grid = Grid()
    for part in args.parts:
        check_part(grid, part, out, aux, args.detail)


if __name__ == '__main__':
    main()
