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
