"""Enumerate square-zero arrow tuples over F_2 and test the layer interval."""
from itertools import product


def span(vectors):
    subgroup = {0}
    for vector in vectors:
        subgroup |= {x ^ vector for x in subgroup}
    return subgroup


def dim(subspace):
    return len(subspace).bit_length()-1


def images(matrix, source, target):
    result = []
    for x in range(1 << source):
        y = 0
        for j in range(source):
            if x & (1 << j):
                y ^= (matrix >> (target*j)) & ((1 << target)-1)
        result.append(y)
    return result


def run(dims, arrows):
    vertices = range(len(dims))
    maps = [[images(t, dims[i], dims[j]) for t in range(1 << (dims[i]*dims[j]))]
            for i, j in arrows]
    types = set()
    count = 0
    for data in product(*maps):
        ideal = [span(y for (_, j), f in zip(arrows, data) if j == v for y in f)
                 for v in vertices]
        kernel = [{x for x in range(1 << dims[v])
                   if all(f[x] == 0 for (i, _), f in zip(arrows, data) if i == v)}
                  for v in vertices]
        if any(not ideal[v] <= kernel[v] for v in vertices):
            continue
        types.add(tuple((dim(ideal[v]), dim(kernel[v])) for v in vertices))
        count += 1
    lower, upper = [], []
    for v in vertices:
        loops = arrows.count((v, v))
        inc = sum(dims[i] for i, j in arrows if j == v and i != j)
        out = sum(dims[j] for i, j in arrows if i == v and i != j)
        a = dims[v]
        c, e = (min(a, (loops*a+x)//(1+loops)) for x in [inc, out])
        assert c == max(t[v][0] for t in types)
        assert a-e == min(t[v][1] for t in types)
        lower.append(c)
        upper.append(a-e)
    comparisons = 0
    for m, h in product(range(1, 6), range(1, 5)):
        if any(m*a % h for a in dims):
            continue
        direct = any(all(m*l <= f[v] <= m*u for t in types
                         for v, (l, u) in enumerate(t))
                     for f in product(*(range(0, m*a+1, h) for a in dims)))
        formula = all(h*((m*l+h-1)//h) <= m*u for l, u in zip(lower, upper))
        assert direct == formula
        comparisons += 1
    return count, comparisons


cases = 0
solutions = 0
comparisons = 0
for dims in [(1,), (2,), (3,), (1, 1), (1, 2), (2, 1), (2, 2)]:
    pairs = list(product(range(len(dims)), repeat=2))
    for mult in product(range(3), repeat=len(pairs)):
        arrows = [p for p, b in zip(pairs, mult) for _ in range(b)]
        if sum(dims[i]*dims[j] for i, j in arrows) > 12:
            continue
        c, t = run(dims, arrows)
        cases += 1
        solutions += c
        comparisons += t
print("Dimension and quiver cases:", cases)
print("Square-zero tuples over F_2:", solutions)
print("Common interval tests:", comparisons)
