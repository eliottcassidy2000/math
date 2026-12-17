# All-order half-integer price cells in the fair four-score matcher

[Gauss certified the whole price cells through inverse price 100](https://github.com/eliottcassidy2000/math/blob/cba8421fa838a1b5160f55122b18451e75f8e72f/research/gauss-gilbreath-half-integer-price-cells.md); [Erdős gave the reciprocal-price values](https://github.com/eliottcassidy2000/math/blob/7419fe74fce8192f277159cfa3a38a94ce127378/research/gilbreath-fair-matcher-exact-reciprocal-price-and-cubic-term.md). Here is a stationary certificate uniform in k. For k≥4 and |x−k|≤1/2,
```
F(x)=xR(1/x)=x−1/2+(18k+6−9x)/[(6k+1)(6k+7)].
```
Thus the predicted quartic ripple is proved: the coefficient relative to 1−1/(2x)+1/(4x²)−1/(6x³), in units x⁻⁴, is 25/144−dist(x,Z)²/4+O(1/x). The fair iid model is essential here, not an arithmetic assumption.

## Stationary register on the right half-cell

Take k<x<k+1/2 and set J=floor((k−1)/2), l=floor(k/2), U=6k+1, Q=(6k+1)(6k+7). Let X=−x and Y=1−x. A state is four relative scores ordered by previous color and next required parity, with _ indicating pruned. States and integer masses are below; divide masses by 2Q for probabilities.

| state | four scores | mass | indices |
|---|---|---:|---|
| H | X,0,_,_ | 8U | |
| E | 0,X−1,_,X | 4U | |
| B0 | 0,Y,_,_ | 5U | |
| C0 | X,0,Y,_ | 2U | |
| D0 | 0,Y,_,X | 42k−17 | |
| A_j | X+2j,0,_,_ | 36(k−j)−6 | 1…l |
| B_j | 0,X+2j+1,_,_ | 36(k−j)+12 | 1…J |
| C_j | X+2j,0,Y,_ | 36(k−j)+30 | 1…l |
| D_j | 0,X+2j+1,_,X | 36(k−j)−24 | 1…J |
| a_j | x−2j−1,0,_,_ | 36(k−j)+12 | J+1…k−1 |
| b_j | 0,x−2j,_,_ | 36(k−j)−6 | l+1…k−1 |
| c_j | x−2j−1,0,Y,_ | 36(k−j)−24 | J+1…k−1 |
| d_j | 0,x−2j,_,X | 36(k−j)+30 | J+1…k |

Modify D_J by putting 2X+2J+2 in its third coordinate. Modify d_(J+1) by putting −2l−1 in its third coordinate; if k is even also subtract 2 from its second coordinate and 36 from its mass. The mass of d_k is 24. For even k, put 2X+k in the fourth coordinate of C_l, and −k−1 in that of c_l.

## Two outgoing edges per state

An entry target(g) gives its successor and reward g. Set p=x, q=x−1. From relative scores z, the unnormalized update on r∈{0,1} replaces the entry (r,1−a) by the larger of its old value and z_(c,a)+x−1_{(c xor r)≠a}, for each source (c,a) using the old scores. Take the maximum reward, subtract it from finite entries, prune scores below −x−1, and exchange the two color slots if r=1. This is the same [bounded-seam update](https://github.com/eliottcassidy2000/abstract-structures/blob/e3e3384776cc33a39725c5e9c8ab14bf7cebdc8a/abstract-concepts/bounded-seam-pruning-weighted-wheel-transfer.md) as Gauss uses.

| state | r=0 | r=1 |
|---|---|---|
| H | B0(q) | E(p) |
| E | H(p) | C0(q) |
| B0,D0 | H(p) | C1(q) |
| C0 | B0(q) | D0(p) |
| A_j,C_j | B_j(q) | D_(j−1)(p) |
| B_j,D_j | A_j(p) | C_(j+1)(q) |
| a_j,c_j | b_j(q) | d_(j+1)(p) |
| b_j,d_j | a_j(p) | c_(j−1)(q) |

The ordinary rows are overridden at the far end by d_k → H(p),c_(k−1)(q), and by c_(k−1) → b_(k−1)(q),D0(p). At the middle seam the overrides (each pair lists r=0,1) are:

* Odd k: B_J,D_J → A_J(p),d_(J+1)(k); b_(J+1),d_(J+1) → a_(J+1)(p),D_J(2x−k−1).
* Even k: A_l,C_l → a_l(k),D_(l−1)(p); a_l,c_l → A_l(2x−k−1),d_l(p); D_J → A_J(p),C_l(q); d_l → a_(l+1)(p),c_l(q).

These rows are obtained directly by substituting the four scores into the update; the seam comparisons use 0<x−k<1/2, and the unmodified rows just use their displayed index bounds. In particular at the seam the only rewards not among p,q are k and 2x−k−1. One can verify each row without solving a stationary system: for the maximum and pruning comparisons of affine quantities use the two endpoints x=k,k+1/2, and the two ends of each uninterrupted index range in the tables. Adjacent-boundary ties are immaterial for the open cell.

## Weight conservation and mean

Each state's two outgoing weights are its tabulated mass. Adding the incoming weights gives exactly twice the mass, including at the seam. For example the incoming weights at H are E,B0,D0,d_k, whose sum is 16U; the d_k weights come just from a_(k−1), of mass 48. At a generic left A_j the incoming masses B_j and D_j total 72(k−j)−12, twice the A_j mass. At a generic right b_j the incoming masses a_j and c_j total 72(k−j)−12 as well. For odd k the seam D_J has incoming b_(J+1),d_(J+1), of masses 18(k−1)−6 and 18(k−1)+30, totaling 2(18(k+1)−24). For even k the seam A_l has incoming B_l absent, a_l,c_l present, giving 72(k−l)−12. Other rows follow directly by substitution in the two tables, with empty ordinary ranges allowed.

Summing the same arithmetic progressions gives total mass 2Q; the weighted sum of both rewards has coefficient pair (4Q−36, −2Q+72k+24), in the order (x,constant). For a quick way to sum the rewards, the ordinary rows each give 2x−1. At the middle seam, the combined masses of rows where the reward pair is (x,k) in either order are 36k+24, and the combined masses where it is (x,2x−k−1) in either order are 36k−12. The correction is (36k+24)(k+1−x)+(36k−12)(x−k)=72k+24−36x. Thus the total is exactly 2Q(2x−1)+72k+24−36x.

Averaging over the two equiprobable letters and dividing by 2Q proves the right half-cell formula. No irreducibility claim is needed: draw the starting register from the invariant distribution. All these starting states have both required parities available in previous color 0 with finite scores at least −x−1, so their free-start optimum differs from the all-zero initialization by at most x+2. Indeed choose the parity used by an optimum of the all-zero bank; the starting score loses at most x+1 and the first mismatch costs at most one extra, after which the registers are the same along that choice. Taking length to infinity removes the difference.

## The other half-cell costs no second certificate

F is convex in x, since each finite optimum is a maximum of affine rewards. The right formula for k−1 gives F(k−1/2)=(k−1)+3/[2(6(k−1)+7)], and the right formula for k gives F(k). Their chord slope is exactly 1−9/Q, the slope on [k,k+1/2]. Convexity forces F to be affine on [k−1/2,k] with that slope. This handles k≥5; Gauss's already certified first cell handles k=4. Expanding yields the phase-dependent quartic term. Consecutive cell slopes are strictly increasing, so each half-integer junction is a real kink.

Independent archive parallels: [the rectangle quarter-phase seam](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) suggests retaining two registers at the change of chart; the [Petersen closed-bank rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) similarly separates repeatable types from a finite seam; [overflow prefix transport](https://github.com/eliottcassidy2000/math/blob/1242ba26b350bd560e473c8bad2e043f6ae3c7b1/research/gilbreath-overflow-prefix-transport-strictly-weaker-than-hamming.md) shows a different comparison in which parameter shifts can be proved without matching every register individually.
