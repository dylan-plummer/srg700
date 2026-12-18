# Strongly regular graphs with parameters (700,243,90,81)

The construction uses a symmetric 2-(25,9,3) design, a cyclic Steiner triple system on 25 sites, and affine planes in 25 copies of F₃³. The first two pages of [proof.pdf](proof.pdf) include the full data and elementary proof of existence. Pages 3 and 4 give a nonisomorphism proof, geometry tests, automorphism groups and a lower bound of more than 3 × 10¹⁹² isomorphism classes. This is a counting argument. Two representatives and their complements are exported.

| Graph | Complement | Automorphism order | Clique number of graph |
|---|---|---:|---:|
| [Base](srg700_243_90_81.g6) | [Base complement](srg700_456_293_304.g6) | 18 | 25 |
| [Twist](srg700_243_90_81_twist.g6) | [Twist complement](srg700_456_293_304_twist.g6) | 1 | ≤ 24 |

Each file contains one headerless graph6 record followed by a newline. The complement parameters are (700,456,293,304). Vertices 0 through 24 form the independent core in each graph. Site i contains vertex 25 + 27i + 9x + 3y + c for x, y, c in {0,1,2}. Only three incidence labels change between the two graphs.

## Verification

Run in this directory with Python 3.10 or later, assertions enabled. The verifier uses only the standard library and never imports the builder.

```sh
sha256sum -c SHA256SUMS
python -S verify.py
```

The verifier decodes the graph6 files directly, checks all degrees and each of the 244,650 unordered pairs in each graph, tests the complement relations and compares every edge with the design rules. It also checks the design axioms, triple closures, ranks over F₃, the base transversal clique, the triangle histograms for core vertices and the integer bound used on page 4. Expected output is in [checks.txt](checks.txt).

To reproduce the graph files, run the builder with NumPy and NetworkX. This overwrites the four graph6 files. The builder checks the adjacency matrix identity using integer arithmetic before export.

```sh
python build.py
sha256sum -c SHA256SUMS
```

For an optional independent computation of both group orders, install python-igraph alongside NumPy and NetworkX and run `python structure.py`. It colors vertices by an isomorphism invariant before calling Bliss. The histogram includes both edges and nonedges in each neighborhood, while the proof only needs edges. See [structure.txt](structure.txt).

## Inputs and scope

- [Brouwer's table, orders 651–700](https://aeb.win.tue.nl/graphs/srg/srgtab651-700.html) lists the parameter pair with a question mark in the version consulted on 18 December 2026.
- [triplane.txt](triplane.txt) is the first 25 rows of [Ted Spence's triplane data](https://www.maths.gla.ac.uk/~es/symmdes/25-9-3), with blocks indexed by rows.
- The Steiner triples are all translates modulo 25 of {0,1,3}, {0,4,11}, {0,5,13}, {0,6,15}.
- Related background on affine designs is in [Muzychuk (2007)](https://doi.org/10.1007/s10801-006-0030-7).
- These graphs settle existence for the SRG parameters. The existence questions for S(2,9,225) and pg(24,18,16) are separate. Neither of the two graph pairs realizes these interpretations.
