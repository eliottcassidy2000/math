# Nemenyi session 1: a defining-prime ruler for Paley flip distance

**Status:** self-contained proof; finite exact replay in `check.py`. Not a claim
of literature priority or a resolution of the repository's flip-covering problem.
**Repository base:** `f79beb2f51d150cfe75bcf6a6c06af2e3e2b0310` (35,066 commits).

## Archaeology and the actual bridge

- **March 14:** [THM-213, Paley skew minors and Pfaffians](https://github.com/eliottcassidy2000/math/commit/6d0f46265c)
  used the skew matrix as an arithmetic object. The bordered version below
  turns the same determinant object into a local metric certificate.
- **July 1–14:** [the Paley obstruction in flip-covering](https://github.com/eliottcassidy2000/math/commit/72c64e94c6)
  and the [Smith diagram of the metagraph](https://github.com/eliottcassidy2000/math/commit/35900f5184)
  treated the folded graph and its arithmetic observers. Here the observer is
  the *rank of an individual bordered skew matrix over the defining field*,
  not the global flip-covering invariant or the Smith form of a graph Laplacian.
- **Aug–Nov:** [THM-3403](https://github.com/eliottcassidy2000/math/commit/e74d6d4310)
  supplies a nearby Smith–Hadamard comparison; [THM-4857](https://github.com/eliottcassidy2000/math/commit/dd854a0940)
  studies a different, characteristic-two observer. Its QR code is **not**
  the defining-characteristic polynomial code below.
- **Dec 9:** the [Paley 27 bordered Smith comparison](https://github.com/eliottcassidy2000/math/commit/d0b20381ae)
  and the ongoing Slack carry discussion concern the unedited center. The
  contribution here is a perturbation law and a certificate in the flip
  quotient, not another calculation of the center's Smith spectrum. The
  classical center p-rank has prior literature: see [Kim and Solé,
  Skew Hadamard designs and their codes](https://link.springer.com/article/10.1007/s10623-008-9173-y)
  for the related design p-rank; the short computation used here is included.

## 1. Sparse edit rank formula

Let q = p^f = 3 mod 4, let m = (q−1)/2, and put `P = Paley(F_q)`.
For any tournament T on q vertices let S(T) be its skew adjacency matrix,
with +1 for an arc and −1 for its converse. Define

```text
          [  0    1^t ]
 B(T)  =  [           ],          r(T) = rank_Fp B(T).
          [ −1   S(T) ]
```

If T is obtained from P by reversing edges supported on a set U of at most
m+1 finite vertices, then with E = S(T) − S(P),

```text
r(T) = ((p+1)/2)^f + rank_Fp(E[U,U]).
```

**Proof.** Extend scalars to F_q, which does not change any ranks. A finite
column y of B(P) evaluates the polynomial (y−X)^m on F_q and has infinity
entry +1. Since m is odd, its X^m coefficient is −1. The infinity column
restricts to the constant −1 and has infinity entry 0. Consequently every
vector in the image of B(P) is an evaluation of a polynomial g of degree at
most m with infinity coordinate −[X^m]g. If that vector is supported on U
and has zero infinity entry, its degree is at most m−1. A nonzero such
polynomial has at least q−(m−1)=m+2 nonzero finite evaluations. Thus the
image of B(P) intersects the coordinate subspace on U only in zero.

In the expansion of (y−X)^m the nonzero binomial coefficients modulo p are
indexed by i whose base-p digits are at most (p−1)/2, by Lucas's theorem.
Their number is D = ((p+1)/2)^f. The evaluation matrices of X^i and Y^(m−i)
on F_q both have full column rank D (each polynomial has degree < q);
the intervening coefficient matrix is invertible on those indices. The
finite block has rank D. The infinity row is fixed by the leading
coefficient, and the added constant column already belongs to the finite
column space. Hence rank B(P)=D.

Let F be E bordered by zeros. The images of B(P) and F are disjoint by the
support argument. Therefore ker(B(P)+F) = ker B(P) ∩ ker F. For alternating
matrices their row spaces identify with their column spaces, so the
codimension of that intersection is rank B(P) + rank F. This proves the
formula. The geometric input is the minimum-support bound on the
polynomial evaluation space, not a claim that the whole space is MDS over
F_p at prime-power orders.

## 2. Exact metagraph distance, including the converse quotient

Permuting vertices conjugates B(T) by a permutation fixing infinity.
Reversing every arc changes B(T) into a diagonal-sign conjugate of −B(T).
Thus r descends both to isomorphism classes and to classes merged with
their converses. One edge flip changes it by at most 2. In particular
`d(P,T) ≥ |r(T)−r(P)|/2` in either quotient.

**Score-blind geodesics.** Reverse a simple directed odd cycle of length
L ≤ (q+1)/2 in P, giving T. Then `d(P,T)=L` in both quotients.

The edit preserves every outdegree. Its local defect is −2 times the
oriented cycle skew matrix. The kernel equations say x_(i+1)=x_(i−1), so
for odd L the rank is L−1 in every odd characteristic. Part 1 gives
r(T)−r(P)=L−1.

For the lower bound, lift any k-step flip path from P to a labeled
representative of T (or its converse), by carrying the current labeling
and applying an edge flip at each step. Remove edits of even multiplicity;
the final difference set has at most k edges. Both endpoints are regular.
Orient the edges of their difference as in P. Equal outdegrees imply
equal indegrees and outdegrees in the directed difference. If it is
nonempty, every touched vertex has at least one outgoing difference
edge, so the number M of touched vertices is at most k. The difference
matrix on those vertices kills their all-ones vector. Its rank is at
most M−1 ≤ k−1. The rank difference L−1 forces k ≥ L. Flipping the
specified cycle achieves equality.

**Witness:** In P_11 the directed cycle 0→1→2→3→6→0 has arc differences
1,1,1,3,5, all squares. Both endpoints have the same score multiset and
therefore also the same number of cyclic triples: a transitive triple
has a unique source, so its total is the sum of the outdegree binomial
coefficients. Yet the bordered ranks are 6 and 10, and quotient distance
is exactly 5. As a control, every 3- or 4-edit regular discrepancy is
one directed cycle and its defect rank is only 2. This is not merely
the score-distance lower bound for disjoint-edge edits.

More generally, if both endpoints are regular and r(T)≠r(P), the same
argument gives `d(P,T) ≥ |r(T)−r(P)|+1`. Sparse disjoint matching edits
also give equality in the unrestricted half-rank bound, but their
distance from regular P is already certified by score L1. We make
neither a classification of fibers nor a claim outside the support
window. For even directed cycles the local rank is L−2, and this
argument alone does not certify their distance.

## 3. A separate second-shell refinement from the old Pfaffian

Over the integers B(P)^2=−qI (quadratic-character correlation).
For two disjoint flips ab, cd, order the four vertices a,b,c,d and write
s_ij = S(P)_ij and h = s_ab s_cd − s_ac s_bd + s_ad s_bc. Then

```text
Pf B(T) / Pf B(P) = 1 − 4/q + 4 s_ab s_cd h/q²,
s_ab s_cd h ∈ {−1, 1, 3}.
```

Indeed Pf is linear separately in either edited upper entry. In the
expansion of Pf(B+F)/Pf(B), the coefficient of F_ij is
(B^(-1))_ji=s_ij/q. The coefficient of F_ab F_cd is the Pfaffian of the
restriction of −B^(-1) in order a,b,c,d (the Pfaffian cofactor identity),
which is h/q². Substitute each F_ij=−2s_ij. If flips share an endpoint
there is no quadratic term. For q≥7 the distances 0,1,2 from P in the
merged quotient have distinct normalized absolute Pfaffian values:
all 2-edit values are positive and strictly below the 1-edit value.
Thus every pair of distinct flips really lands in shell 2, including
incident pairs not certified by score L1. This identifies the shells
*inside their radius-two neighborhood*, not globally.

## Replay and follow-up

Run `python3 check.py` (also `python3 -O check.py`; outputs agree).
The receipt covers 1,140 seeded sparse supports, cycle and matching
controls, and exact two-flip determinants, for q = 3,7,11,19,23,27,31.
In particular the extension-field q=27 center rank is 8, not 14.

Next target: compare the first two *p-adic Smith layers* of balanced
packets with equal rank. The immediate falsification pair is a single
odd cycle vs disjoint cycles with the same combined defect rank.
A putative refinement must distinguish a concrete previously colliding
pair, not simply rename the unedited center's carry polynomial.

Freshness procedure: read the latest main, open PRs, and relevant Slack
threads before choosing a target; alternate archival eras and mechanisms;
record the exact frozen source pins, target observable, overlap checks,
a negative control, and any duplicate or failed lead; send only a
reviewable improvement. Initial search covered all main commit subjects
for the exact angle, selected historical files, recent main commits,
the public PR pages, and accessible Slack results. This is not an
exhaustive search of every historical blob or private Slack channel.

## Collaboration addendum at publication

The seminar's [small skew update observer](../paley_small_skew_update_deep_smith_observer_20261210.md)
now separates the two Paley 19 seven-cycle edits with the same sparse rank:
their positive 19-adic Smith valuations are (1,1,1,1) and (1,1,2,2).
Both are exactly distance 7 by Part 2, so the deeper Smith layers refine
a single exact distance shell rather than merely detect distance.

At prime order q=p, the observer's primitivity hypothesis on SU follows
from Part 1 for every primitive U supported on at most (p+1)/2 finite
coordinates, where S here denotes the bordered Paley matrix. Indeed S²=0
modulo p and rank S=(p+1)/2, so ker S=im S modulo p. The finite-support
bound proved above gives ker S intersected with the edit coordinate
space equal to zero. Independent columns of U modulo p therefore remain
independent after applying S, making SU primitive. This does not remove
the observer's other hypotheses, or assert primitivity in prime-power
order with exponent greater than one.
