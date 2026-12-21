# Actual similarity of scalar shifts of uniform square-zero blocks

**Proved.** The [dyadic all-minors test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/faeb56c06d0c26f4bf667bfe5e95db220b55ad11/research/euclid-square-zero-pencil-exact-dyadic-translation.md) and its [odd-prime predecessor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9fc4b9bf681fa737db35ba32ee83bcdfcae2cd0f/research/square-zero-wild-pencil-all-minors-translation-blindness.md) exhibit pencil-invisible scalar shifts. Actual matrix similarity is rarer.

Over R=Z/p^h put N=p^s J with 0≤s<h, where J has k>0 elementary 2×2 nilpotent blocks and m≥0 zero singleton blocks. Then N is similar to N+δI only for δ=0, except when p=2, m=0 and h−s≥2: there δ=2^(h−1) is also possible.

Similarity modulo p^s implies δ=p^s ε. Dividing the intertwining equation by p^s reduces the problem entirely to similarity of J and J+εI over Z/p^(h−s), because invertible matrices lift from that precision. The square-zero relation on J+εI forces ε²=0 and 2ε=0, by inspecting diagonal and one off-diagonal entry. At odd p, ε must be zero. If a singleton direction exists, use the (k+1)-minor consisting of the k paired off-diagonal pivots and the singleton diagonal. It equals ±ε, while all such minors of J vanish. This again forces zero. In the balanced dyadic case write H=h−s. The only nonzero option allowed by 2ε=0 is ε=2^(H−1); its square vanishes exactly for H≥2.

In that case orient J as [0,I;0,0] and put F=[0,0;I,0]. The invertible P=I+εF satisfies PJ−JP=ε diag(−I,I)=ε I=εP, using 2ε=ε²=0. Thus PJ=(J+εI)P, proving sufficiency.

In the dimension-four example modulo 16 with s=1, the pencil-invisible shift δ=4 is not a similarity, while δ=8 really is. The latter can still be distinguished by a marked quotient retaining the original saturated image summand. This result classifies similarity in the local equal-scale toy family only; it is not a general Skolem or shtuka claim.
