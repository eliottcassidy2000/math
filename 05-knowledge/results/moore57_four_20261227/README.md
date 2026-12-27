# Four branches modulo 71

**OPEN.** No degree-57 Moore graph is constructed or excluded here. The results constrain a possible obstruction to extending eigenfunctions over $\mathbb F_{71}$. Failure of interpolation is not a necessary condition for a Moore graph. Even full interpolation alone would leave the graph problem undecided.

## What advanced

Fix a root in a hypothetical simple Moore graph of degree 57 and diameter two. There are 57 branches, each with 56 leaves. Select four. The six perfect matchings give a cubic cover of $K_4$ on 224 leaves. A pair of slots in two distinct selected branches can be adjacent, can meet through one of the other two branches, or can meet at a leaf in an exterior branch. These alternatives exhaust the possibilities and are disjoint. The **same** 2,968 exterior rows must work for all six pairs.

| Assumptions | Result conditional on the graph | Argument |
|---|---|---|
| Arbitrary matchings | Any labels on three branches and fourteen more leaves in the fourth extend to either eigenspace. | [Overlap](OVERLAP.md) and [three translations](FOURTEEN.md) |
| All six internal matchings given by multiplication in one group of order 56 | Every assignment on all 224 leaves extends to the $-8$ eigenspace in $71^{1296}$ ways. No exterior group assumption. | [Abelian](ABELIAN.md) and [noncommutative](REGULAR.md) cases |
| Arbitrary matchings, up to five nonzero values up to sign | No nonzero obstruction. Up to five disjoint signed sums may be prescribed independently. | [Signed counts and rank](ADDRESSES.md) |
| Arbitrary matchings, independent scale per branch on either specified address list | No nonconstant solution even of the exterior equations alone, allowing zero and arbitrary signs. | [Scaled addresses](ADDRESSES.md#moving-the-whole-scale-of-each-branch) |

The two scaled lists are $\{2,4,6,8\}$ and $\{2,4,8,16,32\}$. All 2,109 normalized scale choices per list were included. The first includes the fixed digit 6. The second instead follows the dyadic factors. In particular $25\cdot6=8\bmod71$ joins two of the four addresses directly in the [Fibonacci coordinate](../moore57_nonlinear_20261227/SEVENTY-ONE.md). There were 88 scales requiring a longer separation search for the second list. This is a computation count only.

### What is still possible

The [three-branch proof](../moore57_nonlinear_20261227/SEVENTY-ONE.md) used a cycle recurrence. The underlying hostile example was the locally allowed 105-cycle carrying a nonzero mode. Four branches replace that recurrence by a cubic adjacency $D$. An obstruction to $-8$ interpolation would require $Df=7f$ and $Nf=0$, where $N$ is the exterior incidence array. The parent sums follow from the first condition. Internal singularity alone is insufficient. Two disconnected models still pass the moment checks through degree twelve and fail the full integer pair histograms.

The current results force every such nonzero $f$ to have at least 15 nonzero slots in **each** of the four branches, at least six nonzero values up to sign across the four, and [at least 92 nonzero slots overall](../moore57_nonlinear_20261227/SEVENTY-ONE.md#up-to-91-leaves-in-arbitrary-positions). The six matchings cannot have a common regular group labeling. If the internal cover is connected, its closed transport group must have order greater than 56. The obstruction space projects injectively onto any 42 slots in any one branch, since a difference vanishing there is supported on the other three branches plus fourteen slots. In fact the two supported eigenspaces have **combined** dimension at most 42 and the [exterior rank is at least 179](FOURTEEN.md#a-joint-bound-using-only-the-exterior-rows).

The unresolved test concerns general permutations. It requires a *common* list of rows with the six prescribed pair projections, each grouped into 53 perfect four-way matchings. Matching the six histograms separately forgets which slots share a row. This is an instance of the [retain-local-incidence rule](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting). The earlier [71-word estimate](../moore57_overlap_20261227/COMPLETE.md) was an independent sufficient condition, already extended to [91 missing words](../moore57_nonlinear_20261227/NINETY-ONE.md). No threshold at 71 is assumed here.

## Other results in this session

* [The marked triangle and pentagon](DIHEDRAL.md) gives the three-to-five algebra transition, the normalized $1,8$ transfer for Chan–Pak, a Galois calculation for the golden family in every degree, and two solvable resolvents of degrees 30 and 60. The construction uses a specified trace family. It does not solve general polynomial equations by radicals.
* [The square matrix and eighth turn](WEDGE.md) classify the two one-pair Hamiltonian gains and count signed multiplication-table orbits. The prime-power indicator combines two parities, with five extra prime powers up to 100. The proof leaves the prime-between-squares problem open.
* [The 32 boundary](BOUNDARY.md) follows $31+33$ to a second primitive circle point and the gain pair $23,39$. It incorporates the incoming [reciprocal fruit and tournament parity theorem](../../../research/torus-square-exchange.md) and separates the two triangle hypotheses. The incoming [golden barycentre](../../../research/torus-dihedral-quintic.md) and [determinant masks](../../../research/torus-circle-burnside.md) give further comparisons.

## Reproduction

The proofs specify the tested universes and the main hypotheses. Run the eight `check_*.py` programs from this directory with Python 3.10 or later and assertions enabled. Each should reproduce its adjacent `.out` file. The abelian and regular wrappers compile C++17 programs in temporary directories. Compile `moving.cpp` separately with Clang or GCC as described in [the address proof](ADDRESSES.md), comparing with `moving.out`. The weight file is checked by integer inequalities and needs no optimization software. These are finite checks inside written mathematical arguments, with no formal proof-assistant claim.
