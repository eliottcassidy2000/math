# Logarithmic fifth-ramp bonus at polynomially many caps

This combines the [growing fifth-ramp offset](https://github.com/eliottcassidy2000/math/blob/479d3aac36c5f09957c7d03f66c31153171a3f4a/research/gilbreath_unbounded_fifth_ramp_and_schinzel_many_ramps_20261214.md) with the [quadratic shear for a fixed short fifth ramp](https://github.com/eliottcassidy2000/math/blob/d8c5ab8aa8397eacf7a0760e00e5056f8c461256/research/ramanujan_gilbreath_short_fifth_ramp_quadratic_cap_spacing.md). A different seed makes the potential inert-prime obstruction disappear completely.

**Theorem.** For each fixed \(0<\epsilon<1/2\) and every sufficiently large X, at least \(\gg_\epsilon X^{1/2-\epsilon}\) distinct even caps \(B\in[X,2X]\) admit a cold prefix of length
\[
2B+c_\epsilon\log B
\]
before a first hot half-difference congruent to 1 mod 3. This is unconditional **wheel admissibility**, not unconditional occurrence on consecutive primes. Within the exhibited progression in that interval the step between caps is \(O_\epsilon(X^{1/2+\epsilon})\).

## One split Gaussian mark

For any positive integer s, set
\[
b=2s^2-s+1,\qquad y=4s^2+1,\qquad z=4s^2-4s+2.
\]
Expansion gives \(8b^2-3=y^2+z^2\). If a prime \(p\equiv3\bmod4\) divides this sum, both y,z vanish mod p. Subtracting forces \(4s=1\), and substitution gives \(y=5/4\), impossible for an inert prime. Thus **no** inert prime divides \(8b^2-3\), for every s. This is the isotropic shear from the seed \((b,y,z)=(1,1,2)\), with the fixed mark \(A=4b-(y+z)=1\) before shearing; no factor list larger than 5 needs protecting. The other opposed-center differences for two unit-floor mountains are proportional to 5 and \(4b^2+1\), also inert-free.

Fix \(w\equiv1\bmod3\), \(w\ge4\), and let K equal a sufficiently large absolute multiple of \(w+1\). Let M be the product of odd primes up to K. Use s=Mk for positive integers k. The four charts of the two full mountains have shift \(S=2(b^2-1)\), so \(b\equiv1\bmod M\) makes S vanish in each small prime wheel. After the two mountains, ascend through half-gaps 1 to w and append half-gap \(2w+3\). Its offset is \(2S+(w+2)(w+3)\), lying on the same rising quadratic curve; there are at most \(w+1\) added offsets. The first hot half-difference is \(w+3\) and the cold count is \(4(b-1)+w-1=2B+w-5\) at \(B=2b\), once b is large enough that the appended half-gap respects the cap.

At odd \(p\le K\) the two original signs collapse to the same two charts as in the earlier proof and the new offsets all lie in the ascending chart. At odd \(p>K\) none of the opposed charts coincide at inert primes, as just proved. Merge harmless duplicates. The [squarefree character estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) leaves at least \((p-17\sqrt p)/16-4>w+1\) holes before the new offsets. Modulo 2 the offsets are even. This completes the admissibility proof uniformly in k.

## Spacing and choice of w

Chebyshev's bound gives an absolute C with \(\log M\le C(w+1)\). Choose \(w\equiv1\bmod3\) within O(1) of \((\epsilon/(2C))\log X\), so \(M\ll X^\epsilon\). For the progression
\[
B(k)=4M^2k^2-2Mk+2
\]
the real interval of k with \(X\le B(k)\le2X\) has length \(\asymp\sqrt X/M\). It tends to infinity because \(\epsilon<1/2\); rounding therefore leaves \(\gg X^{1/2-\epsilon}\) integer k. Its increments in the band are \(O(M\sqrt X)\). All these caps admit the same \(w\) and satisfy \(w-5\gg_\epsilon\log B\). Holding w fixed instead gives positively many caps on the square-root count scale for every fixed additive bonus.

This replaces the double exponential height cost of matching a long list of wheels by a quadratic value evaluated on one primorial progression. The structural mark is not just a norm: the two Gaussian coordinates have no common inert prime anywhere in the progression.

## Quantitative cap-count versus bonus

The argument in fact gives the sharp constants of this particular wheel budget. Set K freely, choose the largest \(w\equiv1\bmod3\) with \((K-17\sqrt K)/16-4>w+1\), and then \(w=K/16-O(\sqrt K)\). For any fixed \(0<\eta\le1/2\), let K be the largest integer for which the odd primorial through K is at most \(X^\eta/100\). The prime number theorem gives \(K=(\eta+o(1))\log X\). The quadratic progression then contains \(\gg X^{1/2-\eta}\) caps in **every** sufficiently large dyadic interval \([X,2X]\), each with bonus at least
\[
\left(\frac{\eta}{16}-o(1)\right)\log X.
\]
For \(\eta=1/2\), the absolute slack 100 ensures at least one coefficient k in the progression even if the interval length does not tend to infinity. This gives the \((1/32-o(1))\log X\) bonus in *every* dyadic interval, not only an unbounded sequence. Independently, [Littlewood obtains the same parabolic identity](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md) in the equivalent parameter \(t=2s\). The extra conclusion here is the count throughout a specified interval, and its tradeoff against the achieved bonus.
