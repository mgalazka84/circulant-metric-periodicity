"""Certify ordinary metric dimensions at the finite representatives in the paper."""

import argparse
from collections import defaultdict, deque
from itertools import combinations
from math import gcd

from verify import distances


def word_constants(jumps):
    """Use the uniform recurrence to compute the least onset and maximum defect."""
    m = max(jumps)
    if min(jumps) <= 0 or gcd(*jumps) != 1:
        raise ValueError('positive jumps with greatest common divisor one are required')
    uniform_onset = m * (m - 1)
    stop = uniform_onset + m
    missing = set(range(1, stop))
    steps = tuple(jumps) + tuple(-a for a in jumps)
    lengths = {0: 0}
    queue = deque([0])
    while missing:
        x = queue.popleft()
        for step in steps:
            y = x + step
            if y not in lengths:
                lengths[y] = lengths[x] + 1
                queue.append(y)
                missing.discard(y)
    onset = max((z + 1 for z in range(uniform_onset)
                 if lengths[z + m] != lengths[z] + 1), default=0)
    defect = max(m * lengths[z] - z for z in range(stop))
    radius = 2 * m + defect + max(defect, 2 * onset)
    buffer = radius + max(onset, (defect + 1) // 2) + 1
    return onset, defect, radius, buffer


def collision_masks(d):
    """Mask w indexes exactly the vertex pairs tied by both 0 and w."""
    layers = defaultdict(list)
    for vertex, distance in enumerate(d):
        layers[distance].append(vertex)
    pairs = [pair for layer in layers.values() for pair in combinations(layer, 2)]
    masks = []
    for w in range(len(d)):
        packed = bytearray((len(pairs) + 7) // 8)
        for i, (x, y) in enumerate(pairs):
            if d[x - w] == d[y - w]:
                packed[i // 8] |= 1 << (i % 8)
        masks.append(int.from_bytes(packed, 'little'))
    return masks


def basis_up_to_four(n, jumps):
    """Find a minimum basis of size at most four, or return None."""
    d = distances(n, jumps)
    masks = collision_masks(d)
    if masks[0] == 0:
        return (0,)
    for a in range(1, n):
        if masks[a] == 0:
            return (0, a)
    for a, b in combinations(range(1, n), 2):
        if masks[a] & masks[b] == 0:
            return (0, a, b)
    for a in range(1, n - 2):
        # Try the third landmarks leaving fewest tied pairs first.
        options = [(masks[a] & masks[b], b) for b in range(a + 1, n - 1)]
        options.sort(key=lambda option: bin(option[0]).count('1'))
        for common, b in options:
            for c in range(b + 1, n):
                if common & masks[c] == 0:
                    return (0, a, b, c)
    return None


def certify_period(jumps, expected):
    m = max(jumps)
    onset, defect, radius, buffer = word_constants(jumps)
    first = 16 * (buffer + 5 * m + 2) + 1  # budget four
    values = {}
    for n in range(first, first + 2 * m):
        basis = basis_up_to_four(n, jumps)
        if basis is None:
            raise AssertionError((jumps, n, 'no basis of size at most four'))
        d = distances(n, jumps)
        vectors = {tuple(d[x - w] for w in basis) for x in range(n)}
        assert len(vectors) == n
        values[n % (2 * m)] = len(basis)
        print(f'{jumps} n={n}, residue={n % (2*m)}, basis={basis}', flush=True)
    row = tuple(values[j] for j in range(2 * m))
    assert row == expected, (jumps, row, expected)
    print(f'{jumps} A={onset} D={defect} K={radius} b={buffer} threshold={first}, values={row}', flush=True)
    return first


def check_onset(jumps, first, expected, last_exception):
    """Check every smaller order, recording whether it agrees with the eventual row."""
    exceptions = []
    for n in range(2 * max(jumps) + 1, first):
        basis = basis_up_to_four(n, jumps)
        size = len(basis) if basis is not None else None
        if size != expected[n % len(expected)]:
            exceptions.append(n)
    assert exceptions and exceptions[-1] == last_exception, (jumps, exceptions)
    print(f'{jumps} exceptional orders: {exceptions}; least onset: {last_exception + 1}')


def check_examples():
    assert word_constants((3, 4))[:2] == (6, 10)
    assert word_constants((1, 3))[:2] == (0, 4)
    for n, landmarks in [(14, (0, 2, 4, 6, 8, 10, 12)),
                         (20, (0, 2, 4, 6, 11, 13, 15))]:
        d = distances(n, (1, 3))
        assert min(sum(d[x-w] != d[y-w] for w in landmarks)
                   for x, y in combinations(range(n), 2)) == 2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-orders', action='store_true',
                        help='also certify the least starting order of each row')
    args = parser.parse_args()
    check_examples()
    for jumps, row, last in [((1, 4), (3, 4, 3, 4, 3, 3, 4, 4), 26),
                             ((2, 5), (4, 3, 4, 4, 3, 4, 4, 4, 4, 4), 31)]:
        first = certify_period(jumps, row)
        if args.all_orders:
            check_onset(jumps, first, row, last)
