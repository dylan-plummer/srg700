# Strongly regular graphs with parameters (700,243,90,81) from a triplane and a Steiner triple system

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25504003.svg)](https://doi.org/10.5281/zenodo.25504003)

Graphs, code and a preprint ([`note/srg700.pdf`](note/srg700.pdf)) by Dylan Plummer. Version 2.0, 21 December 2026, archived at [doi:10.5281/zenodo.25504003](https://doi.org/10.5281/zenodo.25504003). Version 1.0 (18 December 2026) is archived at [doi:10.5281/zenodo.25391694](https://doi.org/10.5281/zenodo.25391694).

## Results

Brouwer's table listed the parameter set (700,243,90,81) as open ("?", comment "S(2,9,225)?") when checked on 18 December 2026.

| parameters | complement | construction |
|---|---|---|
| srg(700,243,90,81) | srg(700,456,293,304) | triplane 2-(25,9,3), cyclic STS(25), sites F₃³ |

- **Construction (Theorem 1.1).** Take q a prime power and d ≥ 2, with a = q^(d−1), b = q^(d−2) and w = q^d − q + 1. The input is a symmetric 2-(w, a, b) design and a Steiner 2-(w, q, 1) design. The graph has:
  - an independent core of w points;
  - w sites F_q^d, each joined completely to the core points of its block;
  - edges inside each site between vectors whose last coordinates differ;
  - edges between sites of a common Steiner block where the level sets of linear forms match (one direction per block).

  The result is srg(w(qa+1), qa², a² + (q−2)a, a²), the parameters of the block graph of a Steiner system S(2, a, aw). Within Brouwer's table the members are 63, 70, 221, 255, 546, 700 and 1023 vertices. Only 700 was open.
- **Beyond the table (Section 7, Table 1).** The inputs are available as follows:
  - For d = 2 both designs are projective planes of order q − 1, so every pair of consecutive prime powers q − 1, q gives a graph.
  - For d ≥ 3, Mitchell (Discrete Math. 26, 1979) constructs the symmetric designs whenever q > 2 is a prime power and an affine plane of order q − 1 exists.
  - The Steiner systems exist for q = 3, 4, 5 (Hanani).

  So q = 3, 4, 5 each give an infinite family. For q ≥ 3, none of these parameter sets occurs in the Wallis, Fon-Der-Flaass or Muzychuk families (`verify/prior.py`). The members with q > 2 and 1300 < n < 2·10⁶ are:

  | n | k | λ | μ | q | d | inputs |
  |---:|---:|---:|---:|---:|---:|---|
  | 3705 | 512 | 112 | 64 | 8 | 2 | PG(2,7) (built and checked) |
  | 3965 | 1024 | 288 | 256 | 4 | 3 | Mitchell (61,16,4), S(2,4,61) |
  | 5986 | 729 | 144 | 81 | 9 | 2 | PG(2,8) (built and checked) |
  | 6478 | 2187 | 756 | 729 | 3 | 4 | Mitchell (79,27,9), STS(79) |
  | 15246 | 3125 | 700 | 625 | 5 | 3 | Mitchell (121,25,5), S(2,5,121) |
  | 58804 | 19683 | 6642 | 6561 | 3 | 5 | Mitchell (241,81,27), STS(241) |
  | 65021 | 16384 | 4224 | 4096 | 4 | 4 | Mitchell (253,64,16), S(2,4,253) |
  | 79170 | 4913 | 544 | 289 | 17 | 2 | PG(2,16) |
  | 259065 | 32768 | 4480 | 4096 | 8 | 3 | Mitchell (505,64,8), S(2,8,505)? (not known to us) |
  | 388746 | 78125 | 16000 | 15625 | 5 | 4 | Mitchell (621,125,25), S(2,5,621) |
  | 526330 | 59049 | 7128 | 6561 | 9 | 3 | Mitchell (721,81,9), S(2,9,721) |
  | 530710 | 177147 | 59292 | 59049 | 3 | 6 | Mitchell (727,243,81), STS(727) |
  | 1017825 | 32768 | 1984 | 1024 | 32 | 2 | PG(2,31) |
  | 1046525 | 262144 | 66048 | 65536 | 4 | 5 | Mitchell (1021,256,64), S(2,4,1021) |

- **Relation to Kabanov's construction.** Kabanov (2023) also attaches a coclique through a symmetric design, there to a divisible design graph, which gives λ = μ. Our core is a Hoffman coclique and λ ≠ μ, so by Gavrilyuk–Kabanov the graph on the sites is not a divisible design graph.
- **The graphs on 700 vertices (q = d = 3).**
  - Every clique of size at least 25 meets each site once. The base graph G has exactly nine 25-cliques, and the twisted graph G′ has clique number at most 24.
  - Neither graph is the block graph of an S(2,9,225).
  - Neither complement is the point graph of a pg(24,18,16).
  - |Aut G| = 18 (C₃² ⋊ C₂) and |Aut G′| = 1.
- **Counting.** With the two designs fixed, there are more than 3·10¹⁹² isomorphism classes.
- **Rematching lines (Section 8, new in version 2.0).** Suppose the Steiner design has a subdesign on a − q + 1 sites, and the blocks inside it use the directions that vanish on the first unit vector. Then the lines parallel to the first coordinate axis in these sites can be permuted arbitrarily, and every edge that leaves the subdesign travels with its line.
  - The result is again strongly regular with the same parameters (Theorem 8.1). Its adjacency matrix is conjugate to the old one by an orthogonal matrix fixing the all-ones vector.
  - For q > 2 the core is determined by the graph (Lemma 8.2): it is the only independent w-set C for which the independent w-sets meeting C in w − a vertices cover everything outside C.
  - So a rematched graph in which some site receives lines from two sites does not come from the construction, nor from its affine-design variant (Corollary 8.3). For q = 3 this happens for every d ≥ 3 (Corollary 8.4, using Mitchell's designs and the Doyen–Wilson embedding theorem).
- **Rematched graphs on 700 vertices (Section 9).** The data are the same triplane (blocks renumbered) and an STS(25) with three disjoint Fano subsystems, listed in Appendix A. The resulting family has more than 2^1206 pairwise non-isomorphic asymmetric srg(700,243,90,81), none from the direct construction.
  - None is the block graph of an S(2,9,225): no 28-clique passes through core point 17.
  - More than 80/81 of them have no independent 25-set outside the core, so their complements are not point graphs of a pg(24,18,16). The count of 2^1206 already excludes the others.
  - The witness (Example 9.3, `graphs/*_rematch.g6`) has trivial automorphism group and clique number 17. A local codegree test (Remark 9.4) separates it from the direct construction without Lemma 8.2.
- **Reach.** The pair counts were generalized in four directions:
  - the directions form a two-intersection set;
  - the site graph is a Cayley graph;
  - the Steiner design has any block size;
  - the core is empty, a clique or strongly regular.

  Screening every open parameter set of the table with these equations finds no other open row (Remark 10.1).

## Credit

- GPT 6.3 Astra (OpenAI) found the construction, including the general form of Theorem 1.1, and the original proofs (`construct/site700/`).
- GPT 6.3 Astra also found the rematching of Sections 8 and 9, including Lemma 8.2, the family of Construction 9.1 and the original proofs (`construct/fano700/`).
- Claude Opus 5.5 (Anthropic) carried out the independent audits, the reach screen, the literature check and Table 1 of the family beyond the table. It also wrote `verify/` and the figures, and drafted the note. The author has verified every proof and every computational claim.

## Layout

- `note/`: the preprint (`srg700.tex`, `srg700.pdf`).
  - `figures/make_fig_rematch.py` draws Figure 2 from `graphs/srg700_243_90_81_rematch.g6` and the matching in `construct/fano700/data`. It shows the lines of a site with an internal and an external label, the 63 lines of one group colored by their source site, and the number of distinct neighborhoods of each site of that group in each single site. Every drawn partition is asserted against the data.
  - `figures/make_fig.py` draws Figure 1 from `graphs/srg700_243_90_81.g6`. The figure shows the 13 parallel classes of one site (one class is reserved, the others are tagged with their triples), a triple of sites, the 12 triples through one site, and where a non-adjacent pair finds its 81 common neighbors (3 + 6 + 6 + 0 + 22·3). All of it is computed from the graph.
- `graphs/`: six headerless graph6 files: G, G′ (`_twist`), the rematched witness of Example 9.3 (`_rematch`) and their complements.
  - Core point p is vertex p (0 ≤ p ≤ 24).
  - The vector (x,y,c) of site i is vertex 25 + 27i + 9x + 3y + c.
- `construct/fano700/`: the original package of the rematching, unchanged. It contains its proof note, the indexed constructor, a standard-library verifier with its recorded output (`verification.txt`), the data of Appendix A (`forms.txt`, `triplane.txt`), the witness (`data/`) and its own `SHA256SUMS`.
- `construct/site700/`: the original construction package, unchanged. It contains the proof (`proof.tex`, `proof.pdf`), the builder, a standard-library verifier, the recorded outputs and its own `SHA256SUMS`.
- `verify/`: independent checks; each writes its output to `verify/<name>.out`.
  - `files.py` checks strong regularity, the complements and |Aut| (bliss). It reads the core, sites, triplane, triples and affine labels off the graphs, then recomputes the clique system (ranks 73/73 and 75/76, nine transversal 25-cliques in G, no independent transversals) and the combinatorics of Proposition 4.1.
  - `family.py` is a builder for Theorem 1.1 written from the statement only, with all choices randomized: direction assignments, label bijections, and the relabeling of the Steiner system against the design. It is run on every member up to 1023 vertices. With `iso k`, it also compares k random members of order 700 up to isomorphism.
  - With `big`, `family.py` also builds the members on 3705 and 5986 vertices (planes of orders 7 and 8).
  - `family_table.py` lists the members of Table 1 and checks their feasibility.
  - `prior.py` compares the family with the Wallis, Fon-Der-Flaass and Muzychuk series and with Kabanov's family.
  - `histograms.py` computes the triangle histograms of Proposition 5.1. The core is already separated by the largest triangle count: 81 at every site vertex, and at most 63 at the core points.
  - `bounds.py` does the exact arithmetic of the counting bound and the spectrum.
  - `rematch.py` checks Sections 8 and 9, independently of `construct/fano700/*.py`:
    - It rebuilds the witness from the data with its own builder.
    - It reads sites, lines and source sites off the graph and runs the codegree test of Remark 9.4, with G as a positive control.
    - It checks the ranks, the closure, the frames, the colored triplane and the exact count. The count's inclusion–exclusion formula is compared with brute force on small cases.
    - It builds random members, which come out asymmetric and pairwise non-isomorphic (bliss). Two positive controls show that the normalizations of Construction 9.1 are needed: inverting a group's lines, or negating all constants, gives an isomorphic graph.
  - `reach.py` is the screen of Remark 10.1, run on the open rows of a copy of the table taken on 9 December 2026 (`open_rows_20261209.csv`). The known members serve as controls.

## Verification

```sh
PY=python3 ./verify_all.sh          # about 10 minutes
FULL=1 PY=python3 ./verify_all.sh   # adds random members and isomorphism tests (about 35 minutes more)
```

Requires Python 3.10+ with numpy, networkx and python-igraph.

## License

CC BY 4.0; see `LICENSE`.
