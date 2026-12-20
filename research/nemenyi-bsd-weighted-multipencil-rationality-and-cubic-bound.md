# Many marked pencils sharpen the prime-field rationality test

In the [Chapter 15 rationality test](https://github.com/eliottcassidy2000/math/blob/2f6c0970e2af33ade43f1aca999a04075206fc14/research/shannon-bsd-prime-field-rationality-sharp-half-density-and-height-bound.md), a fixed algebraic coordinate of degree d gives a harmonic prime-field mass at most 1/d. Averaging the x and y pencils can increase a nonrational point's mass up to 3/4. Distinct additional pencils lower this pooling threshold, without needing to know which pencil is rational.

Let P=(x,y) be a fixed algebraic affine point, F=Q(x,y), D=[F:Q]. Choose K distinct projective directions [a_i:b_i] in P¹(Q), and use pencils z_i=a_i x+b_i y with weights w_i≥0 of sum 1. Set w_*=max_i w_i. Assume the same fixed point supplies each local sector bound: its certified mass λ_(i,p) is at most the degree-one sector fraction for Q(z_i) at all but finitely many primes (missing tests count as zero). Then
```
limsup_X [ sum_(p<=X) (sum_i w_i λ_(i,p))/p ] / [sum_(p<=X) 1/p]
  <= [1+(D−1)w_*]/D.
```
In particular a value strictly greater than (1+w_*)/2 forces P rational. At equal weights, the threshold is (K+1)/(2K): 2/3 for three pencils, 5/8 for four, tending to 1/2. A large aggregate of generic shortening credits is not interchangeable with the marked sector inequalities assumed here.

## The conjugate-pair count

Let the D embeddings of F supply distinct affine points P_σ. For a fixed pencil z_i of degree d_i, each of its d_i conjugate values occurs exactly D/d_i times among those points. Thus two uniformly selected ordered embeddings agree on z_i with probability 1/d_i. They coincide with probability 1/D, in which case all pencils agree. For different embeddings, agreement means
`a_i(x_σ−x_τ)+b_i(y_σ−y_τ)=0`.
The vector of differences is nonzero, so at most one projective direction in the bank agrees. Its weight is at most w_*. Hence ∑ w_i/d_i≤1/D+(1−1/D)w_*. Apply the earlier one-pencil upper bound and take a limsup of the finite weighted sum. No distribution of splitting types is needed beyond the individual rationality lemma.

The threshold is sharp even on a nonsingular elliptic curve. For the point (0,i) on y²=x³−x−1 take the x direction at largest weight. It is rational and every other pencil value generates Q(i). Its true harmonic sector masses are 1 for x and 1/2 for every other direction, attaining (1+w_*)/2. For arbitrary given directions one may regard this as sharpness over configurations of directions; the fixed point and given bank can of course have a stricter bound. As a separate deterministic consequence, among any binom(D,2)+1 directions at least one pencil is primitive, since each unordered pair of different embeddings rules out at most one direction.

## The plane cubic gives a second, independent ceiling

If P lies on a nonsingular plane Weierstrass cubic, the fiber of a pencil among the conjugates lies on a line and has at most three points. For the x pencil it has at most two affine points. Hence 1/d_i≤3/D for every direction, and ≤2/D for x. In particular, if x carries weight w_x (zero if absent), the harmonic aggregate is bounded by the smaller of
```
[1+(D−1)w_*]/D           and           (3−w_x)/D.
```
Because D/d_i is an integer, at prime degree D≥5 **every** pencil direction is primitive: no line can hold all D conjugates and the only remaining relative degree is one. At large D this cubic capacity bound is much stronger than the generic collision-count bound.

This separates two genuine comparisons in the BSD readout. A single sector may be averaged over the [abelian prime lanes](https://github.com/eliottcassidy2000/math/blob/e2475c751313b4859c37123e7edc38e1db686234/research/riemann-bsd-rationality-from-abelian-prime-lanes.md), while a bank of pencils must keep distinct projective directions on the *same point*. The counting mechanism is line incidence, akin to the [named Paley trace frames](https://github.com/eliottcassidy2000/math/blob/395ab42533aca28ae529cc6b395046fe7d92e9fc/research/nemenyi-paley-affine-mod32-prime-powers-and-transport.md), but it does not say that scalar traces or local height savings can identify that point.
