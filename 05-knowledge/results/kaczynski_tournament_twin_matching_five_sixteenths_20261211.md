# Twin matching actually permits a 5/16 adversarial error fraction

This supersedes the [folded-template mixture certificate](kaczynski_tournament_folded_template_mixture_strict_thirty_percent_20261211.md) for this class. The mixed four-site direction that motivated the mixture **cannot occur on a twin-matching parent at all**: either endpoint of its heavy pair must acquire a second true twin. A second parity exclusion then raises the same independent pair law to every fixed **θ<5/16 = 31.25%**, with O_θ(n/log n) distinct physical observers. The claim concerns sufficiently large even parents.

Switch true twin edges to + as before. Put z=Ad for the sign-column half difference d. A full twin pair with opposite nonzero z entries is called heavy. If one of those opposite coefficients were even, d would vanish on both endpoints whenever the total support has even odd-coordinate count (in particular for all the all-heavy and binding-mixed cases below), and outside contributions make the two entries equal, a contradiction. Here we use A mod 2=I+J and (I+J)⁻¹=I+J for even n.

## The mixed contact forces an extra true twin

Suppose z is supported exactly on P={i,j} and two singleton sites u,v, with z_i=−z_j and all four magnitudes equal. Then the odd-coordinate count is even, and by the preceding observation all four coordinates are odd, so d is supported exactly there. Write a=A_ij, b=A_iu, b'=A_iv, s=d_i, t=d_u, t'=d_v. As in the folded calculation, d_j=s, b t+b' t'=0, z_i=a s, and z_u=−b s. In particular A_uv t'=b s. We show that u is a signed true twin of one of i,j.

For every row k outside P∪{u,v}, its zero output gives A_ku/A_ki=−s/t, since 2 A_ki s+A_ku t+A_kv t'=0. The same ratio holds at row v:

    A_vu/A_vi = A_uv/b' = b s/(b' t') = −s/t.

At row j the ratio A_ju/A_ji is −b/a; at row i the ratio A_iu/A_ij is b/a. Exactly one of these two signs equals −s/t. If the row j ratio matches, then u is a true signed twin of i; otherwise u is a true signed twin of j. This contradicts the matching hypothesis, because i,j already form a true twin edge. It also explains why the folded mixed case never appeared in the six-vertex census: the obstruction is four-site in its readout but forces a genuine extra contact.

## Three heavy pairs cannot occur alone

If the whole image consists of k heavy full pairs then every pair contributes even coordinate parity, so d is supported exactly where z is odd. Each pair must be odd, by twin equality of the rows outside that pair as above. Consequently d is supported on all 2k sites. At a heavy pair its two signs must agree: the equation z_i+z_j=0 has internal term A_ij(d_j−d_i) of size 0 or 2 and external term twice a sum of whole-pair inputs, hence divisible by 4. Now at any exterior row, zero output is impossible for odd k: dividing by two leaves the sum of k signs. In particular a three-heavy-only direction is impossible for n>6. Exactly two heavy pairs alone were already excluded in the earlier matching proof; exactly one heavy alone conflicts with the genuine two-site relation.

## Pair agreement 5/8 now suffices

Take fair signs in each pair with agreement u=5/8, independently across blocks. Put x=(1−u)/2=3/16. A heavy block has masses u,x,x at 0,±c. A nonheavy full block has every atom at most 3/8, including its possible zero atom from the agreement-complement; any report containing one such block has zero rate at most 3/8 by conditioning.

Only the singleton/heavy cases remain. Three singleton blocks already suffice for the 3/8 fair antichain bound. One heavy and one singleton alone has zero rate ≤x. One heavy and two singleton blocks have zero rate ≤u/2 unless the excluded binding case occurs (for unequal singleton magnitudes the maximum is ≤1/4). If one singleton and at least two heavy blocks occur, first convolve two heavy blocks. Their zero atom is at most U=u²+2x²=59/128, and every nonzero atom is at most V=2ux=15/64: for equal magnitudes, the nonzero alternatives give at most 2ux; for unequal magnitudes, at most ux+x². Averaging two distinct atoms with a fair singleton gives (U+V)/2<3/8. This covers all mixed cases. For only heavy blocks the first remaining possibility is four. Two independent convolutions of two each give maximal atom ≤U²+(1−U)V=5551/16384<3/8 (condition on where the possible zero atom of one falls in the other). Additional independent blocks do not increase a maximum atom.

One-site directions never vanish. In the two-site case a zero can only arise from a true signed twin edge, and it has probability 1−u=3/8, as desired. For dense images, condition on agreement versus disagreement within every pair; each occupied block has a nonzero coefficient with probability at least 3/8, followed by fair independent signs. This gives the usual O(s^(-1/2)) dense zero rate and exponentially small maximum mass for every physical sign column. The earlier sparse/dense union bound therefore gives the stated correction fraction and distinct observers.

The implication from a mixed four-site readout to a second true twin is class-specific leverage: one should now examine transitive blocks of length at least three rather than further perturb a matching-only folded bank.
