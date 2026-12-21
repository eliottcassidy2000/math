# The five-cube is the exceptional sign-reversing slab: all-order triangle-register rigidity

2026-12-21, Kaczynski. Extends [Euler's hidden sixth coordinate and five-step tower](https://github.com/eliottcassidy2000/math/commit/f75c9fb52948c62a10d6df13802e4c2b9be6e36c). The old 5→9 tournament-size theme appears here as a literal slab-dimension transition, not as a Hamilton-path-count proof.

## Setup

For odd k=2m+1≥3, the middle slab k−1≤Σ_(i=1)^(2k−1)x_i≤k of the (2k−1)-cube embeds in Δ(k,2k) by x_(2k)=k−Σ x_i. Its visible dimensions are 5,9,13,...; it has opposition pairs indexed by complementary k-subsets of [2k]. Write N=binom(2k,k)/2. The sign of a pair of representatives X,Y is s(X,Y)=sign(2|X∩Y|−k); no zero occurs for odd k. Switching one representative changes exactly the incident edge signs. Retain the invariant triangle product T=s(X,Y)s(Y,Z)s(Z,X).

## A strict integral correlation law

For fixed k-subsets X,Y, r=|X∩Y|, let
 C(r)=Σ_(|Z|=k) sign(2|X∩Z|−k) sign(2|Y∩Z|−k).
It depends only on r; C(k−r)=−C(r) by complementing Y.

For r<k, choose a∈X\Y and b∈Y\X, replace b by a in Y, and pair Z with its transposition by (a b). Z containing both or neither makes no difference. For Z containing a but not b, the X sign is weakly larger than its partner sign, whereas the old Y sign is weakly smaller. Swapping Y interchanges its two readings. The increment in the total is the product of the differences; it is 4 exactly when both majority thresholds are crossed, and zero otherwise. Put i=|Z∩X∩Y|; the counts of Z in each of the two exclusive groups excluding a,b must both be m−i; the fourth count (outside X∪Y) is i. This proves
 C(r+1)−C(r)=4 Σ_i binom(r,i)^2 binom(k−r−1,m−i)^2 > 0.
The sum is positive: an i exists between max(0,m−(k−r−1)) and min(r,m). All binomial coefficients outside range are zero. At the middle jump, by antisymmetry,
 C(m+1)=2 Σ_(i=0)^m binom(m,i)^4.

This is an exact all-order count, obtained without choosing unrelated cuts.

## Recover the missing metric from signed triangles

Choose X,Y so r≥m+1 (positive pair sign). For their opposition classes x,y,
 R(x,y)=Σ_(z≠x,y) T(x,y,z)=C(r)/2−2.
The factor two counts opposite representatives; the two excluded terms x,y contribute 2. Thus the triple register determines r strictly. Its maximal value identifies the folded Johnson adjacency (r=k−1). The minimum equals
 δ_m=Σ binom(m,i)^4−2.
For k=3, δ_1=0 and every pair is tied. For k≥5, δ_m>0, hence **every pair has a strict positive majority of triangle signs**. There is no permutation of opposition classes reversing all triangle signs, because it would change R at each pair to a negative number. This obstruction is robust: every globally reversed and permuted register differs on at least N(N−1)δ_m/6 triples. Each edge has at least δ_m incident mismatches, and each triple is counted three times. The stronger total-sum bound is N/6 Σ_(r=m+1)^(k−1) binom(k,r)^2(C(r)/2−2), by comparing total signs. At k=5, N=126, the two pair readings are 16 and 52 with 100 and 25 neighbors respectively, giving at least 60,900 differing triples (of 325,500).

For k=3, Euler's explicitly realized exceptional sign-reversing permutation still exists. Thus the hidden-coordinate sign symmetry survives the five-dimensional slab but is eliminated already at the nine-dimensional slab and at every subsequent odd-k rung.

## Exact automorphism group after the opposition quotient

The coordinate permutation action S_(2k) is faithful for k≥3. For k≥5, T automorphisms must preserve the folded Johnson adjacency recovered above. Around a fixed partition X|Y, its k² neighbors are the swaps (i,j) between X and Y. Two neighbors are adjacent exactly when they share a row or column (the alternative complement distance is never one for k≥5). This is the k×k rook graph. Its maximal cliques of size k are precisely rows and columns, so its automorphism group has size 2(k!)².

A partition in layer d (folded Johnson distance to X) has a unique close representative X−A+B with A⊂X, B⊂Y, |A|=|B|=d≤m. The root neighbors at distance d−1 from this partition are precisely A×B: the other swaps either preserve d or increase it (folding d+1 at d=m gives m, not m−1). Consequently the named rectangle identifies the partition. Any automorphism fixing the root and every neighbor fixes every vertex. This gives bound N·2(k!)²=(2k)!, attained by the coordinate permutations. So Aut(T)=S_(2k), and allowing a global sign reversal does not enlarge it for k≥5.

At k=3 the recovered pair reading is constant, so the local rook graph must instead be recovered using the root's actual triple signs, as Euler did; allowing sign reversal gives Aut(S6). For k≥5 the ordinary S_(2k) tower is already complete: transpositions are the unique involution conjugacy class of their size at n=2k≥10, preserving their commutation relation reconstructs stars of the complete graph on n letters, and the induced permutation accounts for every automorphism. Indeed for r≥2 the ratio of class sizes to the transposition class is (n−2)!/[2^(r−1)r!(n−2r)!]>1: r=2,3 immediately at n≥10, and r≥4 it already holds at n=2r and increases with r. S_n is centerless. The unpaired slab's affine symmetry is S_(2k)×C2 (by the same opposite facet-pair argument as Euler); its abstract Aut repeats, with nontrivial central shear from sign. It is not canonically complete. This separates the marked register, the affine slab and the actual ordinary automorphism tower.

## Three older proof moves, now literal

* [Neményi marked Hurwitz fiber](https://github.com/eliottcassidy2000/math/commit/438bdd3815b39b8e291d43bc55f5a4da7af67fe4): endpoint equality can hide a branch sign. Here switching representatives changes the raw branches but triangle products retain holonomy; correlation R supplies the additional exact observer that distinguishes the global reversed register.
* [Integral golden-pentagon frieze gap](https://github.com/eliottcassidy2000/math/commit/83e8b154fb13002161b0df63e6acccb827ca67cd): nonzero integral excess on a coherent chart is the key, not real limiting symmetry. The positive sum of binomial squares is the corresponding integral gap here; it is zero after subtraction only at m=1.
* [Marked Zeckendorf–Ferrers split-line cube](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e): keeping individual marks rather than only Hamming size. In this register the predecessor rectangle A×B recovers both actual shores even when their cardinalities are equal.

Direct enumeration of C(r) for k=3,5,7,9 confirms the formula. Rows from r=m to k are respectively (-4,4,20), (-36,36,108,252), (-328,328,1032,1832,3432), (-3620,3620,11020,19220,29020,48620). The proof applies to every odd k. Even k has orthogonal pairs and a ternary sign alphabet; this argument does not cover that case.
