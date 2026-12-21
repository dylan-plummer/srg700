# Fano rematching on 700 vertices

[Proof](proof.pdf) · [TeX](proof.tex) · [Degree 243 graph](data/700_243.g6) · [Degree 456 complement](data/700_456.g6) · [Exact checks](verification.txt)

This construction gives more than **2^1206 pairwise nonisomorphic asymmetric SRGs with parameters (700,243,90,81)**, and as many complements with parameters (700,456,293,304). The same bound holds after excluding block graphs of S(2,9,225) and graphs whose complements come from pg(24,18,16).

[Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab651-700.html) still showed a question mark at the campaign check. The parameter set had already been realized in [D. Plummer, Strongly regular graphs with parameters (700,243,90,81) from a triplane and a Steiner triple system](https://doi.org/10.5281/zenodo.25391694). The new graphs are provably outside the whole direct construction of that paper, including the affine resolvable design version. No priority claim is made against unpublished examples.

## What changes

Use three disjoint Fano planes inside an STS(25). Each plane accounts for seven sites of 27 vertices, or 63 lines of three vertices. Inside each group only the averages along these lines matter. External links use the differences within the lines. Reassigning those differences among the 63 lines gives a graph with the same strong regularity equations.

A recognition lemma recovers the 25-point core by intersections of maximum independent sets. It works for all the original parameters with q greater than two. It also shows that the rematching operation gives graphs beyond the original construction for q = 3 in every dimension d at least three.

## Reproduction

Run from this directory. The independent proof and graph checker needs only Python 3.10+ and does not call the generator.

    sha256sum -c SHA256SUMS
    python -O verify.py

The checker verifies the design, direction data, ranks, closure, color refinement and family size. It decodes both graph6 files, counts all 244,650 vertex pairs in each graph, reconstructs every edge from the supplied coordinates, and tests the independent-transversal obstruction. It also tests an independent, graph-only obstruction to the direct construction. A comparison of the rank file to the graph can be made by regeneration.

In a direct graph, for any core point p, each row of the matrix of common-neighbor counts within N(p) has exactly 27 entries divisible by nine, including the diagonal. Indeed, for two vertices in one site, the layers and the linked levels contribute multiples of nine. For two distinct sites their own two sites contribute six each and the remaining seven contribute three each, except that the completing site can contribute zero or nine in place of three. Thus the cross-site counts are 30, 33 or 39. In the distributed witness zero vertices pass this test for p.

The constructor requires NumPy. The rank-zero witness is the default.

    python construct.py --out rebuilt
    diff -r data rebuilt
    python construct.py --count
    python construct.py --rank 20261220 --out another
    python -O verify.py another

An optional second graph check uses NumPy, NetworkX and python-igraph. The clique search may take a few minutes. [Results](crosscheck.txt) include clique number 17 for the supplied graph and automorphism order one for both graph files.

    python crosscheck.py

## Index and file formats

Each rank from zero through the family count minus one yields one graph and its complement. Distinct ranks yield nonisomorphic graphs. In increasing order of significance the digits encode the following choices.

1. A nonzero vector of 83 constants modulo sign, normalized with last nonzero entry +1.
2. The form permutations at each site and 83 independent form signs.
3. For each Fano group in order, the plane labeling and the matching.

The number of completions of a partial matching is computed by inclusion-exclusion on the remaining whole sites. If a partial site can still be pure, its pure completions are subtracted. Choosing an unordered pair of source lines for destinations 1 and 2 first makes the orientation canonical.

All indices are zero based. The 25 core points come first. Site i has vertex numbers 25 + 27i + 9x + 3y + c. The two graph6 files contain one record each.

- [triplane.txt](triplane.txt) gives the incidence matrix with blocks as rows.
- [forms.txt](forms.txt) specifies the initial triples and linear forms. The flags are defined in Section 4 of the proof. The Fano groups use the flag F and the other triples use E.
- [labels.txt](data/labels.txt) gives the realized triples. Each line has three sites, the three consecutive length-three coefficient vectors and three additive constants.
- [matching.txt](data/matching.txt) lists the three destination-to-source permutations in line order 9i + 3y + c with i local to its group.
- [rank.txt](data/rank.txt) identifies the witness.

The triplane is a row reordering of the data from Plummer's paper, which credits E. Spence. The STS was obtained by exact cover with three prescribed Fano planes. The indexed construction and all proof checks are independent of the discovery solver. This package is supplied under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
