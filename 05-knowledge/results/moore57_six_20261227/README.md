# Four selected branches and the six common projections

**OPEN.** I did not construct or disprove a degree-57 Moore graph. The **local** problem of putting all six pair projections on the very same 2,968 exterior rows is solved here by two explicit examples. Both fail extension. They distinguish a successful matching construction from a graph on 3,250 vertices satisfying the Moore equation.

## What the examples achieve

At one root there are 57 branches, each with 56 leaves. Selecting four gives six internal branch pairs. Each has three known routes per slot, one direct and two through the other selected branches. The 53 remaining branches must realize the remaining pairs, using the same $53\cdot56$ quadruples grouped into 53 classes of 56. Each class must use every slot exactly once in each coordinate.

| Construction | All six route groups | Exterior rank mod 71 | Obstruction to completion |
|---|---|---:|---|
| [Frobenius permutation on 53 letters](SIX.md) | $A_{56}$ | 221 | Its 126 changed locations fail [the 392-location necessary bound](SUPPLY.md) for a disjoint round of two-class switches. |
| [Three exchanges using the three matchings of four points](SYMMETRIC.md) | $S_{56}$ | 221 | Even an arbitrary disjoint round after these exchanges leaves either an impossible residue target or one nonzero word forced on every leaf of a class. |

Each partial graph specifies 218 of 1,596 branch matchings. All remaining 1,378 matchings would have to connect exterior branches. The [projection formulation](PROJECTOR.md) isolates their exact remaining constraint. A real contraction fixes the action on the image of the selected leaves. A rank-1,452 projection on a space of dimension 2,695 must still produce binary entries. Neither the contraction nor high rank modulo 71 forces those entries.

The examples continue the [three-star construction](../moore57_quadratic_tensors_20261125/THREE-STARS.md) and the [four-branch interpolation results](../moore57_four_20261227/README.md). The earlier 105-cycle and the two moment survivors in the [abelian calculation](../moore57_four_20261227/ABELIAN.md) warn against using local spectral tests alone. The [incidence rule](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting) matters twice. One switch keeps the quadruples and changes their grouping. The other changes the quadruples while preserving all the pair sets. The price argument retains the owners of the rows across a further class, inspired by Lemma 4.1 and Proposition 6.1 of the supplied bilayer paper. The corrected price bound counts both directions of an exchange.

## Structural results independent of the examples

* [Reconstruction](ROOTS.md) classifies the labelled cubic covers giving the same six missing-pair lists. A connected 56-sheet cover is unique. Every ambiguous component has a five-sheet quotient with group $A_5$ and exactly two choices. [Spectral reduction](SPECTRA.md) explains how they differ at 71.
* [Arbitrary matchings](PARALLEL.md) require rank at least 195 modulo 71. The joint dimension of supported obstructions is at most 26. A nonconstant exterior solution has at least 119 nonzeros. This permits interpolation on **any 118** selected leaves in the four branches. The earlier **182** bound uses three whole branches plus fourteen leaves, a different quantifier.
* [The digit construction](DIGITS.md) turns $7,8,9$ into a projective action with 56 labels. All 752 normalized semilinear cases permit arbitrary values on all 224 leaves for eigenvalue $-8$. For eigenvalue $7$ there is one unresolved case. The [Fano character calculation](FANO.md) requires at least five active positions there and gives a specific 213-leaf interpolation set.
* [Signed Collatz and Chan–Pak](COLLATZ.md) derives a convergence test from averages of a score on eight consecutive residues modulo 9. The fixed-point marks give 7 and 21, but attained counts imitate them to every finite depth. This obstructs finite congruence tests for the two gaps. Neither universal conjecture is proved.

## Reproduction and reusable graphs

In this directory run each `check_*.py` with Python 3.10 or later, assertions enabled and `-B`. Compare its output to the matching `.out` file. The Fano search requires a C++17 compiler and builds in a temporary directory. The price and quadratic certificates use integer arithmetic and require no optimizer. These are written proofs with finite tests, without a proof-assistant verification claim.

The [graph checker](check_graphs.py) verifies both partial graphs independently of the path tables. It checks all 479,752 two-step pairs for repetition and triangles. Use `python3 -B check_graphs.py A56` or `python3 -B check_graphs.py S56` to print the 15,457 undirected edges of either graph as space-separated vertex pairs. Vertex 0 is the root, 1 through 57 are parents, and leaf $x=0,\ldots,55$ in branch $i=0,\ldots,56$ has index $58+56i+x$. The group code for slot $x$ is $8+x$.

The open construction needs a different set of rows, a different resolution of those rows, or a trade outside the proved exclusions. Even surviving the supply inequalities still leaves the binary projection condition.
