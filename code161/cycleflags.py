"""Finite tests for flags on cycles and for maximal ranks at conjugate vertices."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations


def arrays(order, dimension, first=0):
    """Enumerate multisets of (initial vertex, length), with no choice of basis."""
    if dimension == 0:
        yield ()
        return
    for index in range(first, order * min(order, dimension)):
        length, start = divmod(index, order)
        length += 1
        for rest in arrays(order, dimension - length, index):
            yield ((start, length),) + rest


def paths(order, chains):
    """For each basis vector follow its chain one step at a time."""
    ranks = [[0] * order for _ in range(order)]
    for start, length in chains:
        for i in range(length):
            for j in range(length - i):
                ranks[j][(start + i) % order] += 1
    return tuple(tuple(row) for row in ranks)


def flag_test(order, limit):
    # A digit at (vertex, level) counts vectors at that vertex leaving the
    # filtration at that level. Using base limit + 1 precludes carries.
    def weight(vertex, level):
        return (limit + 1) ** (order * vertex + level)

    def histogram(start, labels):
        return sum(weight((start + i) % order, level) for i, level in enumerate(labels))

    @lru_cache(None)
    def flags(chains):
        if not chains:
            return {0}
        (start, length), rest = chains[0], chains[1:]
        offers = [histogram(start, labels) for labels in combinations(range(order), length)]
        return {total + offer for total in flags(rest) for offer in offers}

    total = pairs = feasible = 0
    for dimension in range(1, limit + 1):
        groups = defaultdict(list)
        for chains in arrays(order, dimension):
            ranks = paths(order, chains)
            natural = sum(histogram(start, range(length)) for start, length in chains)
            groups[ranks[0]].append((chains, ranks[1:], natural))
            total += 1
        for group in groups.values():
            for chains, small, _ in group:
                possible = flags(chains)
                for _, large, target in group:
                    ordered = all(x <= y for row, bound in zip(small, large) for x, y in zip(row, bound))
                    assert ordered == (target in possible), (order, chains, small, large)
                    pairs += 1
                    feasible += ordered
        flags.cache_clear()
    return total, pairs, feasible


def partitions(size, bound):
    if size == 0:
        yield ()
        return
    for part in range(min(size, bound), 0, -1):
        for rest in partitions(size - part, part):
            yield (part,) + rest


def conjugate_test():
    count = 0
    for order in range(2, 10):
        for size in range(1, 21):
            full, tail = divmod(size, order)
            upper = tuple(full * (order - j) + max(tail - j, 0) for j in range(order))
            attained = False
            for parts in partitions(size, order):
                chains = [(start, length) for length in parts for start in range(order)]
                actual = paths(order, chains)
                assert all(max(row) <= bound for row, bound in zip(actual, upper))
                attained |= all(min(row) == bound for row, bound in zip(actual, upper))
                count += 1
            assert attained
    return count


if __name__ == "__main__":
    print("Dimensions 1 to 7, ordered pairs with equal vertex dimensions")
    print("order  arrays  pairs  feasible")
    for ell in (2, 3, 4):
        print(ell, *flag_test(ell, 7))
    print("Conjugate vertices, orders 2 to 9, dimensions per vertex 1 to 20, index 1")
    print("Partitions checked", conjugate_test())
