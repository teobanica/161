# Arithmetic easiness IV: approximation and integral orbits

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the transcript and Section 12 of `161.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `hasse4.py` | `hasse4.txt` |
| `twovertices.py` | `twovertices.txt` |
| `cycleflags.py` | `cycleflags.txt` |
| `squarezero.py` | `squarezero.txt` |

The cycle test enumerates increasing labels on chain bases independently of the comparison of path ranks. It also checks the formula for maximal ranks when all vertices are conjugate by enumerating partitions. These tests concern the finite combinatorics of the geometric arrays.

The square-zero check enumerates arrow matrices for bounded quivers over the field of 2 elements. The other tests compare class counts, rank domination and determinant residues in the finite examples.
