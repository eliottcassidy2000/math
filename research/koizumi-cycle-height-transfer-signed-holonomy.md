# A sign around the cycle changes the height obstruction

The [path-folding extension](https://github.com/eliottcassidy2000/math/blob/35b55d87e93a4742dbca63a94d584c5f2698b940/research/koizumi-height-transfer-path-splits-into-affine-cycles.md) of [Koizumi's signed domino transfer](https://hexagonmath.org/pdf/2612.03977v1) produces cycle components. The signed weighted version also distinguishes two possible cycle seams. Let h≥4 be even and let the base be an h-cycle with edge signs ±1. Write ε for their product. Marked sign switches at vertices preserve ε, and every such cycle is equivalent to a cycle with one seam of sign ε.

Put d=gcd(h,b), L=h/d for odd b. Then the [height transform](https://github.com/eliottcassidy2000/math/blob/a96f630d441c316c352717fd70033c99f0ad7d48/research/koizumi-signed-domino-composable-height-transfer.md) v_b(A) is a direct sum, up to relabeling and sign switches, of d cycles of length L carrying seam sign ε. Here length 2 is interpreted as two parallel seam edges: they add to weight 2 for ε=+1 and cancel for ε=−1. Indeed A=S+S^(-1) for the signed cyclic shift with S^h=ε I, and the Chebyshev recurrence gives v_b(A)=S^b+S^(-b). Each underlying orbit of S^b has length L and signed return ε^(b/d)=ε, since b/d is odd.

For any positive odd n write d=gcd(h,n). The **absolute** signed domino counts are
```
positive seam: n if d=1, and 0 otherwise;
negative seam: 2^(d−1), with no missing odd heights.
```
For the positive seam the eigenangles are 2πj/h. The ±2 endpoints contribute n after taking the square root in Koizumi's absolute spectral formula. If d>1, the angle 2π/d is a nonendpoint with vanishing sine at height n. If d=1, multiplication by n permutes the remaining sine factors, so they cancel in absolute magnitude. For the negative seam the angles are (2j+1)π/h, j=0,…,h−1. No angle runs into a sine zero at odd n, as its numerator stays odd and h is even. Multiplication by n distributes these angles, modulo 2π, onto the negative seam angles of length L=h/d, each d times. For any even H the absolute product of the H sines of these angles is 2^(2−H): apply the product of 1−z over the H/2 roots of z^(H/2)=−1, with each root repeated twice in the sine read. Therefore the quotient of the full sine products is 2^(2d−2), and its square root gives the claimed count.

This realizes the old tournament orientation-gauge distinction: every local switch can move the negative mark, but the product around the closed loop survives. The single sign separates affine linear growth with holes from a bounded gcd read without holes. It is an exact signed-weighted result, beyond the paper's unsigned simple base graphs, not a statement about Hamilton path counts or degree-57 existence.
