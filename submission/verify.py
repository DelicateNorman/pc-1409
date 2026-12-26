"""Exact checks for PC-1409 using only the standard library."""
from itertools import combinations_with_replacement, product
from collections import Counter


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def reduce18(terms):
    """Sum c*zeta**k modulo zeta^6-zeta^3+1, with zeta^18=1."""
    p = [0] * 18
    for c, k in terms:
        p[k % 18] += c
    for k in range(17, 5, -1):
        p[k - 3] += p[k]
        p[k - 6] -= p[k]
    return tuple(p[:6])


def check_bell(z=(-5, 6, -1), d=(0, -6, 6), sign=-1):
    check(sum(z) % 18 == sum(d) % 18 == 0, 'order three')
    counts = Counter()
    for t in product(range(3), repeat=3):
        terms = []
        for settings in product(range(2), repeat=3):
            h = sum(settings)
            exponent = sum(z[j] + b*d[j] for b, j in zip(settings, t))
            terms.append(((1, sign, 1, 2)[h], exponent - 6*(0, 2, 1, 0)[h]))
        E = reduce18(terms)
        if len(set(t)) == 1 or len(set(t)) == 3:
            expected = 6 if len(set(t)) == 1 and t[0] != 1 else 3
            check(E == reduce18([(expected, 0)]), 'sum-zero sector')
            counts[expected] += 1
        else:
            square = reduce18((x*y, k-j) for x, k in terms for y, j in terms)
            check(square == reduce18([(9, 0)]), 'other sector')
            counts['abs3'] += 1
    return counts


def projector(powers=(0, 1, 2)):
    """Check (4) entrywise, expanding the local Fourier matrices."""
    triples = list(product(range(3), repeat=3))
    S = [x for x in triples if sum(x) % 3 == 0]
    for x in triples:
        for y in triples:
            diff = tuple(b-a for a, b in zip(x, y))
            phase = sum(b*b-a*a for a,b in zip(x,y))
            terms = [(27*int(x == y and x in S), 0)]
            for u in powers:
                for v in S:
                    entry = u*phase + sum(a*b for a,b in zip(v, diff))
                    terms.append((1,6*entry))
            cycle = x in S and len({a % 3 for a in diff}) == 1
            target = 27*(int(x == y) + int(cycle))
            check(reduce18(terms) == reduce18([(target,0)]), 'sector identity')
    return len(triples)**2


def planes(prefix=()):
    if len(prefix) == 9:
        yield prefix
        return
    n = len(prefix)
    lower = max(prefix[n-3] if n >= 3 else 0, prefix[n-1] if n % 3 else 0)
    for h in range(lower, 4):
        yield from planes(prefix + (h,))


def grid(max_weight=6):
    """Enumerate increasing 3x3 heights and integer additive separators."""
    total = set(planes())
    left = total.copy()
    for m in range(max_weight + 1):
        pairs = list(combinations_with_replacement(range(m+1), 2))
        for a, b, c in product(pairs, repeat=3):
            if max(a[1], b[1], c[1]) != m:
                continue
            values = [x+y+z for x in (0,)+a for y in (0,)+b for z in (0,)+c]
            # At each score admit every triple at that score as positive.
            groups = {}
            for i, v in enumerate(values):
                groups.setdefault(v, []).append(i//3)
            h = [0]*9
            left.discard(tuple(h))
            for v in sorted(groups, reverse=True):
                for j in groups[v]:
                    h[j] += 1
                left.discard(tuple(h))
    check((len(total), len(left)) == (980, 4), 'threshold coverage')
    a, b = (5, 15, 19), (7, 11, 21)
    for scale in (9, 3, 1):
        check(sorted(i//scale % 3 for i in a) == sorted(i//scale % 3 for i in b),
              'coordinate multiplicities')
    for h in left:
        positive = lambda i: i % 3 >= 3 - h[i//3]
        check({tuple(map(positive, a)), tuple(map(positive, b))} ==
              {(True,)*3, (False,)*3}, 'separation obstruction')
    return len(total), len(total)-len(left), len(left)


def reject(name, fn):
    try:
        fn()
    except AssertionError as error:
        print(f'Rejected {name} ({error})')
    else:
        raise AssertionError('accepted ' + name)


if __name__ == '__main__':
    print('Exact projector entries', projector())
    print('Exact E counts', check_bell())
    print('Total, represented, obstructed grids', grid())
    reject('wrong shift phase', lambda: check_bell(z=(-4, 6, -2)))
    reject('reversed second-setting ratio', lambda: check_bell(d=(0, 6, -6)))
    reject('wrong sign of negative probabilities', lambda: check_bell(sign=1))
    reject('duplicated Fourier basis', lambda: projector((0, 1, 1)))
    reject('weight cap five', lambda: grid(5))
