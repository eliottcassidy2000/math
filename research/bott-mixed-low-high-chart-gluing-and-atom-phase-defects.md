# Joint free gluing with arbitrary low and high bits

Extend the [signed variable-low-bit criterion](https://github.com/eliottcassidy2000/math/blob/e5c54e08b005e531079e35f7474dde4371346bdc/research/bott-variable-low-bits-unbounded-helly-sharp-packet-size.md) and the [common-low-bit mask criterion](https://github.com/eliottcassidy2000/math/blob/a075b4893d09eb4a0cde27f5e82bf5ac78dbad07/research/bott-joint-diagonal-gluing-marked-shadow-radical.md). Now coefficients p_ji are arbitrary odd classes mod 8.

For each chart j write its coefficients as σ_ji+4u_ji with σ_ji in {+1,−1} and u_ji in F₂. Choose chart 0 as reference. Partition coordinates into atoms indexed by the full relative low-sign pattern τ=(σ_ji/σ_0i)_j. Within each atom the sign ratio τ_j is constant, so write the high difference mask D_j on that atom by p_ji−τ_j p_0i=4D_ji mod 8. All binary forms below are the ordinary coordinate dot product.

The binary shadow of a joint free lift decomposes on the atoms by the signed-unit source argument, unchanged by high bits because bilinear differences give the same binary flip masks. Integral lifts need not split: even entries outside an atom can still contribute to a quadratic value. The following equations account for them.

Choose independent binary basis vectors b_α for a decomposed self-dual C, each supported on one atom, and lift as b_α+2z_α. Every chart contributes the following binary equations, for each α and each distinct pair α,β:
```
Σ_i z_αi(1+b_αi) = (Σ_i p_ji b_αi)/4 mod 2,
z_α·b_β + z_β·b_α = (Σ_i p_ji b_αi b_βi)/2 mod 2.
```
These hold because all p_ji are odd and a binary lift squares to 1 at its one-coordinates and to 4z_αi at its zero-coordinates; the bilinear cross term is twice the indicated dot products. In particular the left sides are chart-independent.

The exact criterion is: choose a binary self-dual subspace on each atom on which q₄,0=Σ p_0i b_i mod4 vanishes, taking their direct sum C. Require every high difference mask D_j on that atom to be orthogonal to the chosen subspace. This is the same condition for either sign ratio: negating a base numerator divisible by four does not change its quotient by four modulo two. The remaining lift test is that overall base phase cancels; *there is no requirement of atomwise base phase cancellation*. The global binary shadow contains the global all-ones word and the lift count is just the ordinary base lift count 2^[1+N(N−2)/8] for a fixed full shadow; every base lift of that shadow works for all charts, since their agreement on the displayed equations is independent of z. At a cross-atom basis pair the right side vanishes; inside an atom negating the base does not alter its residue mod two after division by two, and high bits have no effect there.

Thus the usable form of the test is:
- Global base sum 0 mod8;
- each atom has low imbalance 0 mod8, its within-atom high masks are even, and their span is singular in its split binary space;
- no atomwise requirement on the base sum mod8.

For a concrete warning take chart 0=(1,7,1,7) with high bit changed on one coordinate of each opposite pair, giving (5,7,5,7) as the actual base. Use chart 1 equal to the actual base on the first pair and its negative on the second, without further high mask. The base has sum 24 and chart 1 has sum 0; both individual atoms have base sum 12≡4 mod8. The two pair-shadow basis words lift jointly by the displayed equations despite neither atom supporting an integral free lift alone. The common lift uses both atoms. This is the same issue as the named mixed generators in the four-fiber packet, now exact for the arbitrary chart collection.
