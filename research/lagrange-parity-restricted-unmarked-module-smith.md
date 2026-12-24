# Exact Smith factors of the parity-restricted unmarked module observer

Fix order n≥3, d=floor((n−1)/2), e=n−2d∈{1,2}. After subtracting the known t^n, the parity polynomial has formal lattice L=t^e Z[t²] of degree at most n−2. The [full unmarked substitution bank](https://github.com/eliottcassidy2000/math/commit/6ee34d3426f0acd199e9f7b2c6d9aae85fab3c30) is integrally equivalent on those coefficients to the rows (i−1)! Δ^i f(0), i=1,…,n−2. Its exact Smith factors are

    D_j=(j−1)! j^(e−1) (2j−1)! ,     j=1,…,d.

The restriction to the even-coefficient lattice 2L multiplies every factor by two. Actual tournament profiles lie in the corresponding affine lattice; this is not a claim that realizable profiles fill it. The precise [odd-prime rank](https://github.com/eliottcassidy2000/each-problem/commit/8bc401235794cf69119f410aea85fa4480d74f64) follows, and the formula extends it to all prime powers, including the even-coefficient ambient lattice at powers of two.

## Proof

Use the monic triangular basis f_j(t)=t^e ∏_(i=1)^(j−1)(t²−i²). For e=1 it equals (2j−1)! binom(t+j−1,2j−1), so every integer evaluation is divisible by (2j−1)!. For e=2 multiply this equality by t and use

    t binom(t+j−1,2j−1) = j [binom(t+j,2j)+binom(t+j−1,2j)].

Thus each integer evaluation is divisible by a_j=j^(e−1)(2j−1)!. Also f_j vanishes on 0,…,j−1 and f_j(j)=a_j. Therefore all rows i<j vanish, and for i≥j the entry (i−1)! Δ^i f_j(0) is divisible by (j−1)!a_j, with equality on the diagonal. After dividing column j by D_j the first d rows are unit lower triangular and the remaining rows have integer entries. Elementary integer row operations reduce the normalized matrix to the vertical stack of I_d and zero; apply those operations to the original matrix to get D. The displayed factors form a divisibility chain: the consecutive ratio is j(2j)(2j+1) for e=1 and (j+1)(2j)(2j+1) for e=2.

The proof also shows that the bank of raw evaluations f(t) at integer t has Smith factors a_j, not D_j. In the substitution problem the extra factorial really comes from the permutation of interior visits. The first k physical triangular probes recover the first k weighted differences by the unit triangular context change of basis, and therefore the first k Smith coordinates.

## Consequences

For modulus m the number of observable formal profiles is ∏_j m/gcd(m,D_j), and the analogous count on the ambient even lattice uses 2D_j. At prime power p^a the active number of coordinates is the number of j with v_p(D_j)<a (or v_p(2D_j)<a). Lower bounds for adaptive linear queries follow by restricting to the p-torsion subgroup of the observer image, where each read has at most p answers. For general m take the maximum of those counts over its prime-power factors. This is attained by the same initial segment of triangular probes, since the factors are ordered by divisibility. The lower bound concerns the formal observable space, not the finite set of actual tournament types.

At n=27 the first five 3-adic valuations are 0,1,1,3,5. Thus mod 3 has one active coordinate, mod 9 has three, and mod 81 has four. On the ambient even-coefficient lattice the first four 2-adic valuations are 1,2,5,6. Mod 2 is constant, mod 4 has one active coordinate, and mod 64 has three. Checked 17,020 normalized entries using exact forward differences for 3≤n≤48.

The [Plasma resampling example](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L559-L595) separately distinguishes one nested sample from independently resampled rows: a stationary positive-entropy source can have all-zero initial row probability of order 1/N. Our finite-lattice proof makes no probabilistic or orbit assertion.
