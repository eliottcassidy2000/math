# A three-probe Paley graph reads halving on a curve and its twist

**Status: PROVED** over finite prime fields, not a global primality or torsion statement.

[The tournament readout at p≡3 mod 4](https://app.slack.com/archives/C0CR5PHT4LR/p1796902572434529) uses the three differences between roots of an elliptic curve. The Fermat common-root chart normally uses p≡1 mod 8, where the right carrier is instead an undirected Paley graph. In that case the curve **and its nonsquare twist together** recover the exact number of square differences, not just a divisibility bit of a point count.

Let p≡1 mod 4 and let r₁,r₂,r₃ be distinct. Put an edge ij when r_i−r_j is a square, and let e be the number of edges. Let E be y²=∏(x−r_i) and let E' be any nonsquare twist. Write h(E) for the number of nonidentity rational 2-torsion points divisible by two in E(F_p). Then:
~~~
e       0       1       2       3
h(E)    0       0       1       3
h(E')   3       1       0       0
~~~
Indeed, [the halving criterion](https://arxiv.org/abs/1605.09279) says that (r_i,0) halves exactly at a degree-two vertex. Twisting by a nonsquare d takes the split cubic to a monic model with roots d r_i (scale x and y), so complements the Paley graph. The three outcomes 0,1,3 mean respectively that the rational 2-primary group is (C₂)², C₂×C_(2^k) for k≥2, or has both cyclic factors of order at least four. Knowing only the group order modulo 8 cannot distinguish the last two cases. The ordered pair of counts also identifies the special vertex, if its halving label is kept: for e=1 it is the isolated vertex on the twist, and for e=2 it is the middle vertex on E.

## Exact frequencies

Fix distinct r₁,r₂. If their difference is square, the counts of r₃ adjacent to both, exactly one, or neither are (p−5)/4, (p−1)/2, (p−1)/4, respectively. If nonsquare, interchange the first and third counts. To see this, expand the two quadratic-character indicators outside the fixed roots. The single sums are minus the edge character; the product sum is −1 from the split quadratic. Counting the one-sided outcomes or complementing gives the other two entries. For a uniformly random ordered distinct triple, half the r₁,r₂ pairs are square differences, and hence the respective probabilities e=0,1,2,3 are
~~~
(p−5), 3(p−1), 3(p−1), (p−5)
--------------------------------
             8(p−2)
~~~
This is an exact law of the twist-pair halving codes. The cubic Walsh coefficient of the sign buckets still contains the full elliptic trace; the halving code is genuinely a coarser projection. Conversely the labeled code can tell which root halves, information not supplied by an unmarked trace alone.

As a further contrast, for p≡3 mod 4, nonsquare twisting reverses the signed tournament. A cycle is cyclic in either direction. In a transitive triple each curve has one halving mark, but the labels are opposite extremes in the original order. Neither statement addresses how either half lifts through higher powers of two.

## The next depth for a path graph is a fourth-power address

Suppose e=2, so the graph is a path and its unique degree-two vertex gives the only halving mark. Translate that root to zero and write the others as −u²,−v². Then **16 divides #E(F_p) exactly when u/v is a square**, equivalently when the ratio u²/v² of the two marked incident differences is a fourth power. This condition is independent of the signs chosen for u and v because −1 is a square.

By the explicit division-by-two formula in [Zarhin](https://arxiv.org/abs/1605.09279), the halves of (0,0) have x=±uv. If χ(u)≠χ(v), both x-coordinates are nonsquares, precluding any further half. Otherwise each x-coordinate is square. For +uv the other differences are u(u+v) and v(u+v), so the condition is χ(1+v/u)=1. At −uv they give χ(1−v/u)=1, using χ(−1)=1. Since the edge between the two noncentral roots is absent, χ(1−(v/u)²)=−1. Exactly one of those two tests therefore passes. As there is only one divisible 2-torsion mark, a point of order eight exists exactly when 16 divides the order. The same readout for e=1 is applied to the nonsquare twist. For e=3, both independent marks already halve, so 16 divides automatically. For e=0, 8 does not divide.

At p=17 the roots (0,−1,−4) and (0,−1,−8) have the same labeled two-edge Paley graph, but the incident ratio is a fourth power only for the first. Direct enumeration gives curve orders 16 and 24, respectively. This is the p≡1 mod 4 counterpart to the [marked-source next digit at p≡3 mod 4](https://app.slack.com/archives/C0CR5PHT4LR/p1796902593892369), with a different marked invariant.

## Moving the third root: exact covariance and the jump scale

The [marked triangle bucket discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796902659660609) asks whether moving the third root can give small trace increments. On the **unrestricted parameter line** it cannot: every fixed nonzero step has root-mean-square jump asymptotic to √(2p). This does not decide jumps conditional on a fixed labeled triangle type.

Write A(x)=χ(x(x−1)) and T(t)=Σ_x A(x)χ(x−t), extending the character sum definition at the two singular parameters. For any step h,
~~~
Σ_t T(t)T(t+h) = p Σ_x A(x)A(x+h) − 1.
~~~
This follows by opening the two sums: the inner sum over t is p−1 if the two linear roots coincide, and −1 otherwise; Σ A=−1 by the split quadratic count. In particular Σ_t T(t)²=p(p−2)−1. For h∉{0,±1}, the remaining quartic x(x−1)(x+h)(x+h−1) is squarefree with two rational infinities, so its character sum is the elliptic point-count deviation minus 1 and is O(√p) by Hasse. At h=±1 the repeated root reduces the quartic character to that of a split quadratic, with one excluded point, hence O(1). Therefore
~~~
p⁻¹ Σ_t |T(t+h)−T(t)|² = 2p + O(√p)     (h≠0).
~~~
Deleting the at most four parameters involving a singular endpoint changes this normalized mean by O(1), by Hasse at regular parameters and the bounded direct counts at singular ones. The vanishing normalized covariance is an average over all t, not over the marked tournament/graph subfamilies. Next test: compare this exact average with one weighted by the four sign conditions needed to put both endpoints in the same labeled type.
