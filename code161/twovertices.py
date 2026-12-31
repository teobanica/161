"""Finite rank tests for approximation on the split two-vertex fiber.

Compare the rounded maxima criterion with enumeration of all geometric rank pairs for a global module that could specialize to both local types. This tests the integer inequalities. It does not test weak approximation."""
from itertools import product


def rank_pairs(capacity, index):
    """Both arrows use disjoint chains of length two at the two vertices."""
    return [(x, y) for x in range(0, capacity + 1, index)
            for y in range(0, capacity + 1 - x, index)]


def rounded_max(x, y, d):
    return ((max(x, y) + d - 1) // d) * d


def main():
    comparisons = 0
    for d in range(1, 7):
        for n in range(d, 19, d):
            for a in range(0, n + 1, d):
                b = n - a
                capacity = min(a, b)
                global_pairs = rank_pairs(capacity, d)
                split_pairs = rank_pairs(capacity, 1)
                for e in range(1, d + 1):
                    if d % e:
                        continue
                    # The first local index is e. The second place splits.
                    for (x, y), (u, v) in product(rank_pairs(capacity, e), split_pairs):
                        by_enumeration = any(X >= x and X >= u and Y >= y and Y >= v
                                             for X, Y in global_pairs)
                        by_formula = (rounded_max(x, u, d) + rounded_max(y, v, d)
                                      <= capacity)
                        if by_formula != by_enumeration:
                            raise AssertionError((d, n, a, b, e, (x, y), (u, v)))
                        comparisons += 1
    if comparisons != 90783:
        raise AssertionError(comparisons)
    print("Split two-vertex rank comparisons:", comparisons)


if __name__ == "__main__":
    main()
