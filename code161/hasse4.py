"""Finite consistency checks for this paper. Python 3, standard library only.

Theorem on the discriminant: enumerate all pairs U,V over F_3 with U^2=V^2=I and VU+UV=2I. Count conjugacy orbits by transvections and a sign change, independently comparing the counts to the possible chains. Also test the separate mod-5 integral obstruction and a two-copy lift."""
from itertools import product


def matrix_ops(n, p):
    I = tuple(int(i == j) for i in range(n) for j in range(n))

    def mul(a, b):
        return tuple(
            sum(a[i * n + k] * b[k * n + j] for k in range(n)) % p
            for i in range(n) for j in range(n)
        )

    def transvection(i, j, q):
        t = list(I)
        t[n * i + j] = q % p
        return tuple(t)

    return I, mul, transvection


def split_fiber(n):
    I, mul, transvection = matrix_ops(n, 3)
    invol = [u for u in product(range(3), repeat=n*n) if mul(u, u) == I]
    twice = tuple(2*x for x in I)
    pairs = {(u, v) for u in invol for v in invol
             if tuple((a+b) % 3 for a, b in zip(mul(u, v), mul(v, u))) == twice}
    total = len(pairs)
    sign = (2,) + I[1:]
    gens = [(sign, sign)] + [
        (transvection(i, j, 1), transvection(i, j, -1))
        for i in range(n) for j in range(n) if i != j
    ]
    semi = nonsemi = 0
    while pairs:
        u, v = pairs.pop()
        if mul(u, v) == I:
            semi += 1
        else:
            nonsemi += 1
        todo = [(u, v)]
        while todo:
            u, v = todo.pop()
            for g, h in gens:
                image = (mul(g, mul(u, h)), mul(g, mul(v, h)))
                if image in pairs:
                    pairs.remove(image)
                    todo.append(image)
    predicted = sum((r+1)*(n-2*r+1) for r in range(n//2+1))
    assert semi == n+1 and semi+nonsemi == predicted
    print(f"F3 n={n}: {total} pairs, {semi} semisimple and {nonsemi} nonsemisimple orbits")


def determinant_check():
    units = range(1, 5)
    squares = {z*z % 5 for z in units}
    assert squares.isdisjoint({2*z % 5 for z in squares}) and {1,4} <= squares
    # diag(2,1,2,1) times scalar correction diag(3,3,1,1) has determinant 1 mod 5.
    assert 2*2*3*3 % 5 == 1
    print("F5: one-copy determinant obstruction, two-copy determinant correction")


if __name__ == "__main__":
    for n in (1, 2, 3):
        split_fiber(n)
    determinant_check()
