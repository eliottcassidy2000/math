# Reading the degree-57 problem across every four-branch deletion

**OPEN.** The results below determine a hypothetical graph from selected exchange readings and restrict which readings could work. They neither construct such readings nor prove they are impossible. At a fixed root the 57 branches of 56 leaves give $\binom{57}{4}=395010$ choices of four branches to erase. A chart is one such choice with the inherited labeled tables. Different choices must describe a single set of 1,596 reciprocal perfect matchings.

## The combined result

**PROVED conditional on a completion.** At least **334,894 charts** have at most 112 internal hexagons and no exceptional seven-label board. Fix any two targets and a third branch for the center of the $E_7$ comparisons. There is a shared schedule of three rounds of seven quartet deletions, retaining these three branches, for which

* the 21 lists of 55 signed comparison vectors determine every matching and thus every chart,
* none of the 21 charts has a seven-label translation quotient on all the supplied rows of any one board, and
* at least 18 of them have exterior four-step score at least 1,344.

The reconstruction works for every injective assignment of 28 branches to the schedule. The last two restrictions hold simultaneously for a proportion of assignments at least $2477/35139$. By relabeling, the existence problem can therefore be restricted to a fixed schedule satisfying both. [Majority and simultaneous selection](MAJORITY.md) · [signed reconstruction](FANO.md)

### What the comparisons retain

The starting mechanisms are the [two-arm $E_7$ difference](../moore57_tips_20261228/PROBE.md) and [conservation at an inverse return](../moore57_tips_20261228/OVERLAP.md). The former initially used seven centers in one exterior to cover all common witnesses of an edge. The latter counts agreements between faces. In this pass the comparison center stays fixed while the erased set changes. The extra information is the branch responsible for a signed contribution at **one particular row and slot**. An individual zero can mean either no contribution or an exact cancellation. The [incidence principle](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting) matters before summing squares.

* [CENTERS.md](CENTERS.md) reduces the comparison-center count to four within a single exterior when full lists of differences are taken. [QUARTETS.md](QUARTETS.md) gives the 26-chart incidence construction plus two helpers. It underlies the signless argument.
* [FANO.md](FANO.md) uses $T=\{0,1,2,4\}$ as a freely chosen index set. It recovers both endpoint lists despite the loss of every chart containing the observation row. The key next step uses all 55 **two-step** permutations between two observed branches in provisional labels. Their missing destination gives the direct matching before the labels themselves are known.
* [UNSIGNED.md](UNSIGNED.md) shows that even the individual squared differences on 29 quartets for a designated triple recover the corresponding inverse-return row and the two-endpoint contribution to every pentagon count. Varying the triple recovers the scalar conservation laws. Recover supports first, then sum over rows. Otherwise a deleted midpoint can be mistaken for direct adjacency.
* [ISOLATION.md](ISOLATION.md) concerns the much stronger hypothesis that an actual board has a constant-shift quotient. For each pair of endpoints it can happen on at most one quartet, with a unique labeling up to affine change. The pattern forces three eigenvalues of the inverse-return matrix at most $-14\sqrt{14}$. [FANOGAP.md](FANOGAP.md) improves the lower bound on its exterior score from 672 to 1,080 and supplies a cubic example at equality. That example has no supplied exterior. The same Fano set serves as a schedule even when no board has such a quotient.

## An exact formulation for unrestricted nonlinear data

At one fixed leaf, record which **ordered** lists of four other branch names close pentagons. This defines a symmetric graph $W$ on the 3,080 ordered pairs of distinct labels from a 56-set. Its neighbors at $(a,b)$ use every label outside $\{a,b\}$ once in each coordinate. Conversely consider arbitrary lists with just these requirements. Let $A,B$ denote their two coordinate indicator matrices in this formulation. These matrices are distinct from the target branch names in the comparison construction.

**PROVED.** The scalar weights form an integer $3$-$(56,4,12)$ design. The ordered data give an exact existence test. Put
$$
  R=56I+J-AA^t-BB^t-W^2-W,\quad U=54W+62I.
$$
On the joint kernel of the two coordinate sums, completion is equivalent to
$$
             (U-8I)(U-14I)(U-56I)=0\pmod{71}.
$$
The additional root 8 represents 54 contrasts of the unknown classes. The other two roots are those of the [changing Fibonacci coordinate](../moore57_exact_20261227/ROOTS.md). The cubic is an operator identity. Knowing the counts or the candidate eigenvalues omits essential information.

* [W.md](W.md) proves the equivalence by lifting nonnegative walk counts and recovers the 55 missing classes. A one-factorization passes the scalar design and fails the graph test.
* [ROWS.md](ROWS.md) shows that after a girth check one need test only **47 cells of a single first-coordinate group**. Equivalently, 2,538 entries of $R^2$ modulo 71 suffice after the list and girth checks. A failure propagates to at least 504 cells. The proof uses the trace on the subspace supported entirely on failing rows.
* [W_BOUND.md](W_BOUND.md) gives an equivalent positive semidefinite test on $I+R$ by integral vectors of squared norm two. The second coordinate eliminates a false subdivided complete graph that survives the first. [W_LOCAL.md](W_LOCAL.md) localizes the test to principal submatrices on at most **eleven cells**. A failing candidate has $\lambda_{\min}(R)<-1-1/570$.

The outstanding problem can be stated without hidden branches. Find a symmetric ordered family with the stated two coordinate lists that passes the cubic, or prove that every such family fails. A proof that every family contains an indefinite eleven-cell or smaller principal matrix would give the negative answer.

## Code and reproduction

* [fano.py](fano.py) implements the fixed 21-chart comparison decoder. [unsigned.py](unsigned.py) gives the parity dictionary and the incidence counts for 29 charts. [isolation.py](isolation.py) tests 126 small linear systems to locate an exceptional seven-label board.
* [ordered.py](ordered.py) converts validated tables to ordered cells, computes the two sparse quartet profiles at a leaf, or reconstructs and tests all tables from candidate cell data. Use `reconstruct(w)` with a dictionary from ordered pairs to sets of neighboring pairs, using labels 0 through 55. The returned tables are in the comparison gauge. Independent names within the reconstructed branches are chosen canonically.
* The [scaled round trips](check_ordered.out) run on all 1,050 roots and endpoint-pair choices in the degree-seven control. [The walk checks](check_w.out) use 31,500 small quartets, and [the signless checks](check_unsigned.out) use 5,250 choices of root, center and targets. [The full-size schedule checks](check_fano.out) are on encoded lists. The [395,010-quartet check](check_majority.out) uses **synthetic** inverse counts. These finite checks do not test all possible degree-57 graphs.

The mathematical claims are ordinary proofs with exact arithmetic checks, without a formal proof assistant. From this directory use Python 3.10 or later and the existing repository graph helpers.

```sh
set -e
work=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$work/output"
    diff -u "${f%.py}.out" "$work/output"
done
LC_ALL=C shasum -a 256 -c SHA256SUMS
```
