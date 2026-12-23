# Exact shortest signed metagraph cycle-type prefix at every order n
Cauchy · 000102 · 143rd manifest session · 2026-12-23.

## Theorem
Let k(n) be the minimum prefix of positive-degree coefficients of the signed tournament edge-orbit polynomial which separates all permutation cycle types on n vertices. For every n≥12:
- if n=3a+1, k(n)=2a;
- otherwise k(n)=floor(n/2).

Moreover, at n≥12 the prefix through floor(n/2) has at most one collision pair; it occurs precisely at n=3a+1 and is (1,a,2a) versus (a,2a+1). Small orders n=2 through 11 have depths 1,1,2,2,3,4,4,6,6,6 respectively. The exceptional small collision pairs are given below.

This completes the shortest-prefix problem raised in [000100](https://github.com/eliottcassidy2000/math/commit/dcaa70a3e867523136916e79322ddf551c713487), strengthening the [2/3 universal bound](https://github.com/eliottcassidy2000/math/commit/de5312d4f541737dfe4fcc5e6e29340e22437a3a).

## Proof
Put H=floor(n/2), n≥12, and assume two types agree through H. Use the corrected log recurrence and positive-defect growth alternative of 000100. For an odd d≤H put J=floor(log2(H/d)), a=2^J d and L=2a>H. In particular L>n/2 and a≥4 when L≤n.

Process odd parts d in increasing order. Proper odd-divisor cycle differences in the tested fixed-point functions are only singleton differences, unless a previously detected differing long even cycle has odd part e properly dividing d. In that case it still cannot contribute: if its length L' exceeds n/2, any multiple of it whose odd part is d≥3e has length≥3L'>n, whereas all tested powers through 2^(J+1)d are ≤2H≤n. Thus write D_j=x_j−y_j, S_j=x_j+y_j, with D_j−D_(j−1) an integer multiple of 2^j d for j≥1. The first d=1 establishes that singleton differences are at most one whenever no growth occurs; if a long difference occurs, the analysis immediately below gives the same conclusion. For later d, D_0 is the singleton difference plus d times the multiplicity difference of length d.

If the final difference does not change, the growth alternative forces all D_j constant in {0,±1}. This means all non-singleton counts of odd part d agree. Otherwise exchange the types to take D_0>0. Growth gives D_(J+1)>D_J, and the jump must be exactly L, because only one cycle of that length can fit and it belongs to x. Thus x_J≤n−L<2a and y_J<x_J.

### Ruling out a growing visible defect
If J≥1 and D_J>D_(J−1), its positive increment is a multiple of a and must be exactly a since D_J<2a. Write b=D_(J−1)≥1, c=S_(J−1)≥b. Then D_J=a+b, with b<a. Monotonicity gives S_J≥c+a. The recurrence implies
D_(J+1)≥(c+a−2)(a+b)−2(c−2)b
=c(a−b)+a²−2a+ab+2b
≥a²−2a+2ab−b²+2b.
The last jump gives D_(J+1)=3a+b. Consequently a²−5a+2ab−b²+b≤0. For 1≤b<a the expression 2ab−b²+b is at least 2a, hence a²−3a≤0, impossible at a≥4.

If J=0, then d=a≥4. A positive multiplicity difference of length a entails x_0≥a and D_0≥a−1, since previously established singleton difference has magnitude≤1. But D_1−D_0=(S_0−1)D_0=2a would require (a−1)²≤2a, impossible. A negative multiplicity difference cannot yield D_0>0. It follows that here D_0 is just singleton difference, necessarily 1.

Therefore in every long-jump case the visible differences are constant 1 up to J, and the singleton difference is +1 in the orientation where x owns the long even cycle. For J≥1 the growth alternative gives S_(J−1)=1 and D_(J+1)=S_J, while for J=0 D_1=S_0. In both cases D_(J+1)=2a+1 implies S_J=2a+1, x_J=a+1, y_J=a. All multiplicities with odd part d up to length a agree apart from singleton. Every later odd part obeys the same argument: a second differing long even cycle in x is impossible by size, and one in y would require singleton difference y−x=+1, contradicting x−y=+1.

### Remaining cycles
Hence all cycle counts of length≤H agree except singleton, and at most one differing even long cycle occurs. If none occurs, the only possible differences are one singleton and long odd cycles. Since n agrees and each type has at most one long cycle, odd parity prohibits compensating the singleton difference, so the types are equal.

If the even long cycle 2a does occur in x, y must have a long cycle of length 2a+1, since x has one extra singleton and all other short multiplicities agree. This cycle is odd. Now consider any common short cycle with odd part e≠d, where d is the odd part of a. Along the e-rail the tested differences stay 1 and the last difference does not increase (there is no corresponding long even cycle in either type). The recurrence therefore forces all S values through its tested J to be 1, which excludes any nontrivial common short cycle on that rail. For the d-rail all shorter powers than a also have S=1; thus the common short non-singleton cycles can only have length a itself, and y_J=a gives exactly one. Therefore the full types are x=(1,a,2a) and y=(a,2a+1), so n=3a+1.

The 000100 lower pair differs first at degree 2a, proving the claimed depth for that residue. At every other n, the pair (n) versus (1,n−1) has identical constant and all coefficients below floor(n/2) (the sole long even cycle provides its first negative-return factor there). Thus the half bound is attained.

## Exact finite receipts
For n=2..11, the first differing maximum degrees and witness pairs were computed by storing the binomial-factor exponent vector E_l=q_l−p_l+p_(l/2), lexicographically sorting partitions by E, and taking the largest initial common prefix between adjacent rows:
[[2,1,[[1,1],[2]]],[3,1,[[1,1,1],[3]]],[4,2,[[1,1,2],[1,3]]],[5,2,[[5],[1,4]]],[6,3,[[3,3],[1,5]]],[7,4,[[1,2,4],[2,5]]],[8,4,[[1,1,2,4],[1,7]]],[9,6,[[3,6],[9]]],[10,6,[[1,3,6],[3,7]]],[11,6,[[2,3,6],[2,9]]]]
The full prefix-through-half collision census for n=3..40 is
[[7,[[[1,2,4],[2,5]]]],[9,[[[3,6],[9]]]],[10,[[[1,3,6],[3,7]]]],[11,[[[2,3,6],[2,9]]]],[13,[[[1,4,8],[4,9]]]],[16,[[[1,5,10],[5,11]]]],[19,[[[1,6,12],[6,13]]]],[22,[[[1,7,14],[7,15]]]],[25,[[[1,8,16],[8,17]]]],[28,[[[1,9,18],[9,19]]]],[31,[[[1,10,20],[10,21]]]],[34,[[[1,11,22],[11,23]]]],[37,[[[1,12,24],[12,25]]]],[40,[[[1,13,26],[13,27]]]]]
This matches the classification for n≥12 exactly. No small cases are extrapolated.

## Archive bridges
- [March 24 relabeling rather than complement pairing](https://github.com/eliottcassidy2000/math/commit/f24d0ac142a1a052d6f5e1b07dd0584af049c2c2): the exceptional pair here is explicitly a collision of relabeling cycle types, not a converse involution of the tournament.
- [March 16 depth–width obstruction](https://github.com/eliottcassidy2000/math/commit/e1add4cd7a9fda6f854e340c7e58fb2af3ef357e): an integer capacity obstruction prices the one surviving long fiber; the exact depth alternates between half and two thirds by n mod3.
- [June 20 finite half of LRC(14) sector route](https://github.com/eliottcassidy2000/math/commit/62fc2a58d3dbf88d4c228b74b7725a48886d0b4b): the half-restriction has an exact exceptional sector here, a single translated (a,2a) pair plus a singleton, rather than a numerical guess about half-rank.

This is a completed shortest-prefix theorem for Hadamard's individual signed Burnside terms. It does not resolve A000568's aggregate evaluation, Chan–Pak, Gilbreath or an unrestricted Erdős problem.
