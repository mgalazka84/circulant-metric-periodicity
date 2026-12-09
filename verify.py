"""Finite checks for the circulant metric dimension manuscript. Python 3.9+."""
from collections import deque
from itertools import combinations
from math import gcd


def distances(n, jumps):
    """BFS distances from zero in the finite graph, independent of the proof."""
    answer = [-1] * n
    answer[0] = 0
    queue = deque([0])
    steps = tuple(jumps) + tuple(-s for s in jumps)
    while queue:
        v = queue.popleft()
        for step in steps:
            u = (v + step) % n
            if answer[u] == -1:
                answer[u] = answer[v] + 1
                queue.append(u)
    assert min(answer) == 0
    return answer


def small_basis(n, jumps):
    """Exact enumeration by size. A translate of every nonempty basis contains 0."""
    d = distances(n, jumps)
    pairs = list(combinations(range(n), 2))
    universe = (1 << len(pairs)) - 1
    masks = []
    for w in range(n):
        mask = 0
        for bit, (x, y) in enumerate(pairs):
            if d[(x-w) % n] != d[(y-w) % n]:
                mask |= 1 << bit
        masks.append(mask)

    for size in range(1, n + 1):
        for others in combinations(range(1, n), size - 1):
            covered = masks[0]
            for w in others:
                covered |= masks[w]
            if covered == universe:
                return (0,) + others
    raise AssertionError("The vertex set must resolve the graph")


def checked_maximum(n, jumps, required):
    """Validate the hypotheses shared by the finite reduction and the short-pair test."""
    if not jumps or min(jumps) < 1 or gcd(*jumps) != 1:
        raise ValueError("Expected a nonempty set of positive jumps with gcd one")
    m = max(jumps)
    if n <= 2 * m or required < 1:
        raise ValueError("Expected n > 2m and at least one required landmark")
    return m


def reduce_order(n, jumps, required=1):
    """Return an equivalent order for the minimum-cardinality problem."""
    m = checked_maximum(n, jumps, required)
    threshold = 128 * required * m**3
    if n < threshold:
        return n
    return threshold + (n - threshold) % (2*m)


def resolves_locally(n, jumps, landmarks, required=1):
    """Check all short pairs using a single BFS. The input labels are residues modulo n."""
    m = checked_maximum(n, jumps, required)
    radius = min(4*m*m - 2*m, n//2)
    d = distances(n, jumps)
    members = tuple({w % n for w in landmarks})
    for start in range(n):
        for separation in range(1, radius + 1):
            end = start + separation
            count = sum(d[(start - w) % n] != d[(end - w) % n] for w in members)
            if count < required:
                return False
    return True


def candidate_checks():
    for jumps in [(1,), (1, 2), (2, 3)]:
        m = max(jumps)
        for required in (1, 2, 3):
            threshold = 128 * required * m**3
            for n in (threshold-1, threshold, threshold+1, threshold+4*m-1):
                reduced = reduce_order(n, jumps, required)
                assert reduced <= min(n, threshold + 2*m - 1)
                assert n < threshold or (reduced >= threshold and (n-reduced) % (2*m) == 0)
        # Compare the bounded test directly against all pairs on a circle with distant pairs.
        n = 2 * (4*m*m - 2*m) + 35
        d = distances(n, jumps)
        wide = [base + shift for base in (0, n//4) for shift in range(2*m)]
        for members in ((), (0,), tuple(range(m)), wide, wide + wide):
            for required in (1, 2, 3):
                unique_members = set(members)
                direct = all(
                    sum(d[(x - w) % n] != d[(y - w) % n] for w in unique_members) >= required
                    for x, y in combinations(range(n), 2)
                )
                assert resolves_locally(n, jumps, members, required) == direct
        assert resolves_locally(n, jumps, wide, 2)
    assert resolves_locally(24, (2, 5), (0, 6, 16, 1))


def contraction_checks():
    cases = 0
    for m in range(1, 7):
        radius = 4*m*m - 2*m
        for mask in range(1 << (m-1)):
            jumps = [j for j in range(1, m) if mask & (1 << (j-1))] + [m]
            if gcd(*jumps) != 1:
                continue
            for n in (3*radius + 18, 3*radius + 19):
                d = distances(n, jumps)
                for s in range(radius+1, n//2+1):
                    for w in range(n):
                        if d[w] == d[(w-s) % n]:
                            assert d[(w-m) % n] == d[(w-s+m) % n], (jumps, n, s, w)
                    cases += 1
    return cases


def transfer_checks():
    cases = 0
    for jumps in [(1,), (2, 3), (1, 4), (1, 2, 4), (2, 5), (3, 5)]:
        m = max(jumps)
        radius = 4*m*m - 2*m
        buffer = 8*m*m
        for n in (12*buffer + 52, 12*buffer + 53):
            longer = n + 2*m
            d, e = distances(n, jumps), distances(longer, jumps)
            # Cuts at -1/4 and n/2-1/4. The second track starts at ceil(n/2-1/4).
            middle = (n+1)//2

            def lift(v):
                return v if v < middle else v + m

            # An inserted position repeats the starting profile m positions to its left.
            origins = {lift(v): v for v in range(n)}
            for y in range(longer):
                if y not in origins:
                    origins[y] = origins[y-m]
            for w in (n//5, n//4+2, (3*n)//4-1, (4*n)//5):
                new_w = lift(w)
                for y, x in origins.items():
                    a, b = (x-w) % n, (y-new_w) % longer
                    for s in range(1, radius+1):
                        old_increment = d[(a + s) % n] - d[a]
                        new_increment = e[(b + s) % longer] - e[b]
                        assert old_increment == new_increment, (jumps, n, w, x, y, s)
                    cases += 1
    return cases


def check_one_three():
    """Independent BFS tests of the exact example, including all rooted 4-sets at small orders."""
    rooted_four_sets = 0
    for k in range(2, 33):
        n = 6 * k + 2
        half = n // 2
        d = distances(n, (1, 3))
        distinguished = {x for x in range(n) if d[x] != d[(x + 2) % n]}
        assert distinguished == {3*j for j in range(2*k + 1) if j != k}
        polar = (0, 1, half, half + 1)
        distance_vectors = [tuple(d[(x - w) % n] for w in polar) for x in (half - 2, half + 2)]
        assert distance_vectors[0] == distance_vectors[1] == (k + 1, k, 2, 1)
        explicit_basis = (0, 1, 4, 5, half + 1)
        assert len({tuple(d[(x-w) % n] for w in explicit_basis) for x in range(n)}) == n
        if k <= 8:
            translates = {frozenset((w + shift) % n for w in polar) for shift in range(n)}
            full = (1 << n) - 1
            masks = [sum(1 << ((w + x) % n) for x in distinguished) for w in range(n)]
            for a, b, c in combinations(range(1, n), 3):
                covers = masks[0] | masks[a] | masks[b] | masks[c]
                assert (covers == full) == (frozenset((0, a, b, c)) in translates)
                rooted_four_sets += 1
    # Reconstruct the four rows of Figure 3 from actual graph distances.
    n, k = 14, 2
    d = distances(n, (1, 3))
    inverse = pow(3, -1, n)
    rows = {}
    for w in (0, 1, 7, 8):
        center = (inverse * w + k) % n
        covered = {(inverse * x) % n for x in range(n)
                   if d[(x - w) % n] != d[(x + 2 - w) % n]}
        assert covered == {(center + shift) % n for shift in (-2, -1, 1, 2)}
        rows[center] = covered
    assert set(rows) == {0, 2, 7, 9}
    assert set.union(*rows.values()) == set(range(n))
    assert len(small_basis(8, (1, 3))) == 6
    for n in (14, 20, 26):
        assert len(small_basis(n, (1, 3))) == 5
    return rooted_four_sets


if __name__ == "__main__":
    candidate_checks()
    print("Finite reduction and local candidate checks passed.")
    print("Nonlocal separations checked:", contraction_checks())
    print("Start/landmark insertion profiles checked:", transfer_checks())
    print("Rooted four-sets checked for jumps one and three:", check_one_three())
    for n in (14, 24):
        basis = small_basis(n, (2, 5))
        assert len(basis) == (7 if n == 14 else 4)
        print(f"C_{n}(2,5): dimension {len(basis)}, basis {basis}")
