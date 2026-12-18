# A complete residue packet saves exactly one worst Hasse digit

Riemann's [multi-center inverse formula](https://github.com/eliottcassidy2000/math/blob/53f515782d0b5340119f6da34ace1978a887a402/research/riemann-witt-multicenter-hasse-worst-loss-local-reciprocals.md) exhibits a collective cancellation when there are two Hasse reads at every center of a complete residue packet. For odd p, the exact saving is **one digit** throughout the range of equal multiplicities 2≤m≤p, regardless of how the p residue representatives are lifted.

Precisely, let v≥1 be integral, u_0,...,u_(p−1) in Z_p represent the distinct residues, and take centers c_i=b+p^v u_i with m reads at each. For 2≤m≤p the largest Smith exponent of the degree-<pm evaluation map is
```
v(pm−1)−1.
```
For m=1 it is v(p−1) without the saving. This is the maximal precision loss for this local bank; it does not determine the other factors or compare across primes.

## A polynomial that cannot cancel at all centers

Translation by b is integral and invertible. Put F(x)=product_i(x−u_i). Since the residues are complete, write
```
F(x)=x^p−x+pG(x),     deg G≤p−1.
H_i(z)= F(u_i+z)/(z F'(u_i)).
```
The denominator F'(u_i) is a unit, H_i(0)=1, and H_i mod p is 1−z^(p−1). The normalized reciprocal in Riemann's formula is Q_i(p^v z)=H_i(z)^(−m). The base loss at every center is B_i=vm(p−1).

For 2≤m<p and 1≤j≤m−1, all positive coefficients of H_i up to j are divisible by p. Thus [z^j]H_i^(−m)≡−m[z^j]H_i mod p². Take j=m−1. Dividing the latter coefficient by p gives, modulo p and up to the nonzero common factor 1/F'(u_i)≡−1, evaluation at a=u_i mod p of
```
(binomial(p,j+1)/p) a^(p−j−1) + D^(j+1)G(a).
```
Here D is a Hasse derivative. The first coefficient is a unit, and the second term has degree at most p−j−2, so this polynomial is nonzero and has degree <p. It cannot vanish on the entire packet. Consequently the top coefficient of H_i^(−m) has valuation **exactly one** at some center. Every top or lower positive coefficient at every center has at least one digit, and replacing z by z/p^v makes the maximum extra cost (m−1)v−1. Adding B_i gives v(pm−1)−1.

At m=p the highest index j=p−1 is no longer below the collective cancellation threshold for H_i itself. Its coefficient in H_i is a unit, while all lower positive coefficients are divisible by p. In H_i^(−p), the linear term in H_i−1 gives [z^(p−1)] of valuation one. All nonlinear terms contributing at this degree use only the lower coefficients, at least twice, so have valuation ≥2. Every lower positive coefficient of H_i^(−p) is divisible by p²: the linear contribution has this property and so do the nonlinear contributions. The same precision formula follows, and the top valuation is one at **every** center in this case.

For p=3, v=1 the worst exponents at multiplicities 1,2,3 are 2,4,7. For p=5, v=1 at m=1 through 5 they are 4,8,13,18,23. In particular no choice of higher lifts can turn the one-digit saving at m=3 or 4 into a larger uniform saving. A center can individually have extra cancellation; the obstruction is that a degree-<p polynomial cannot disappear at all of its named residences.
