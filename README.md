# Arithmetic easiness IV: approximation and integral orbits

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 36 pages)](161.pdf) | [LaTeX source](161.tex) | [Code and reference files](code161/)

## How many copies suffice?

Over a Dedekind domain with finite class group of exponent $e$, the optimal uniform number of direct copies for integral conjugacy of size $n$ matrix families is $\gcd(e,n)$. For matrix models of $S_4^+$, just 2 idempotents already exhibit the full obstruction.

We prove descent and weak approximation for fixed geometric orbits of matrix families over global fields. We determine the optimal number of copies for integral conjugacy and apply it to matrix models of easy quantum groups.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code161
python3 -B check.py
```

The [runner](code161/check.py) compares the output of 4 programs with their reference files, ignoring whitespace. See the [expected output](code161/checks.txt), the [program notes](code161/README.md) and [Section 12](161.pdf#page=35) for the scope of the calculations.
