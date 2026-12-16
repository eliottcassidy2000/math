# A fixed pooled sketch detects every four-mask switch

In the [degree-aware pivot patch](https://github.com/eliottcassidy2000/abstract-structures/blob/49a1913eca432715231def4c119ea7e641913b35/abstract-concepts/moore57-support90-degree-aware-pivot-patch.md), one selected grid entry suffices **after** the four erased packets are known. Here select a single bank from the named five-block layouts **before** the erasures. A quotient construction gives 11 pooled integer linear reads modulo 14, reduced to ten by the later coordinate construction noted below. A different bank identifies the unknown binary switch, rather than merely detecting it: the initial 44-bit bound is sharpened to 40 below. At least seven binary reads (three characteristic-seven reads) are needed in the unrestricted four-packet switch model. The result does not claim these upper bounds are optimal, or that a switch is another Moore completion.

## Avoid the difference directions

On each sign there are 90 distinct named five-block columns in the 45-dimensional anchor space. For a prime p consider their reductions over F_p. There are at most binomial(90,2)=4005 projective difference directions. While the ambient dimension d has (p^d−1)/(p−1)>4005, choose a projective direction not in this difference set and quotient by that line. This preserves distinct labels and cannot increase the number of difference directions. Recalculate the directions in the new quotient and repeat. This is constructive: sort or hash the forbidden projective directions and scan until one is absent. At p=2 the last guaranteed quotient is from dimension 12 to 11 (4095 available); at p=7 the last is from dimension 6 to 5 (19608 available). Write the resulting linear maps as L₊,L₋ and identify each codomain with the appropriate extension field F_(p^k), where k=11 or 5. This is only a linear identification; the prescribed field multiplication happens at the next step.

## Multiply the two marked differences

The possible change in the pooled grid is M=(a−a′)(b−b′)ᵀ, up to its nonzero switch amplitude in the field. Here a,a′ are any two positive five-block columns and b,b′ any two negative columns. There is a linear map on all 45×45 pooled matrices given in extension-field notation by
```
Q(M) = sum_(i,j) M_ij L₊(e_i) L₋(e_j).
```
On a switch it is the product of two nonzero label differences. No zero divisors means that the k scalar coefficient reads detect the switch. Use the Chinese remainder theorem entry by entry to combine the 11 binary and five septenary coefficient matrices into **11 integer measurement matrices modulo 14**, padding the shorter bank with zero coefficient matrices modulo seven. This statement concerns switch amplitudes that are units in both characteristics, in particular ±1. It is not a claim for arbitrary fractional LP perturbations or for aggregate errors on the physical graph.

For the lower bound, fix any one positive block pair. For any linear detecting bank, contracting by its fixed difference gives a linear code of the 90 negative blocks. They must have distinct labels or a negative pair would furnish an invisible switch. Hence p^k≥90. This is a bound for the whole abstract family of pair choices; imposing additional true adjacency data may reduce that family.

The methodological link is the older [Farey packing audit](https://github.com/eliottcassidy2000/math/blob/df7a33e5f03a97788c3a8882dde911e39fe8c3fe/05-knowledge/results/affine_smith_farey_ceiling_exact_logarithmic_packing_measure_20261210.md): keep the address separation before applying a coarse read. Here the map is literal linear compression, and the omitted projective direction rather than an interval radius certifies separation. Named rows chosen after erasures, a fixed pooled sketch, and a decoder robust to physical grid flips are three different measurement models.

## Identifying an unknown binary switch (and detecting two overlapping ones)

The [coordinate-by-coordinate sharpening](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md) improves the one-switch detection bank to ten bits or four septenary symbols. Combine those coefficient matrices entry by entry modulo 14 to use ten common reads. The following goes beyond detection and recovers the identity of a switch.

On a shore all 4005 binary pair differences are distinct. Indeed an equality of two differences would give a dependence of two or four distinct blocks; any one of four blocks has at least two private anchors in that collection. Include zero as a label and apply the quotient algorithm to this larger 4006-label set. There are at most binomial(4006,2)=8,022,015 forbidden difference directions. Since 2²³−1=8,388,607, dimension 22 is guaranteed. Thus we can linearly encode every block difference to a distinct nonzero value in F_(2²²).

Let x,y be the encoded positive and negative differences of an unknown unit binary switch. Two extension-field readings suffice:
```
Q₀ = xy,
Q₁ = x²y.
```
They are linear functions of the pooled matrix: for Q₁ square the positive anchor weights before multiplying the negative weights, using the linear Frobenius map in characteristic two. Decode x=Q₁/Q₀ and y=Q₀/x, and look them up in the precomputed tables. Thus **44 fixed parity bits identify all four packets**. In particular XORing two distinct switches, overlapping or not, cannot cancel both reads. This does not promise to decode longer sums. The information lower bound for identification is 24 bits, since there are 4005² distinct switches, plus the option of no switch. A coordinate pivot chosen after the named erasures is much cheaper because it does not have to recover those names.

## Forty bits suffice, and the exact first three-switch aliases

The independent [Frobenius proof](https://github.com/eliottcassidy2000/math/blob/88ad5532cae470247eea660737ee438e7a5787d5/research/moore57-two-switch-universal-frobenius-sketch.md) counts forbidden assignments using pairs of difference labels. Those assignments can instead be counted by their **symmetric difference of packet labels**. The constraints are precisely that XORs on two or four distinct packets have nonzero encoded weight. Several pair-of-pair constraints give the same four-packet equation.

Assign anchor weights successively over F_(2²⁰). Consider a constraint only when assigning its last anchor with a nonzero coefficient. Any fixed anchor occurs in exactly ten of the 90 packets, so it can be active in at most
```
10·80 + 10·binom(80,3) + binom(10,3)·80
= 832,000 < 2²⁰
```
distinct equations. The first term counts two-packet equations; the others count the four-packet equations with respectively one or three incidences at this anchor. Each equation under consideration forbids only one field value, so greedy assignment works. The two Frobenius reads now use **40 binary bits**. This improves the upper bound, not the 24-bit information lower bound.

There is also an exact classification of cancellation of **three distinct switches in the full binary pooled grid**, before applying any sketch. If three nonzero rank-one tensors sum to zero, the first two share one factor: otherwise their sum has rank two on the span of their two independent opposite factors. Their shared factor also occurs in the third tensor. Thus the three switches share one unordered packet pair on one shore. On the opposite shore, the three unordered pairs must have XOR zero as block differences. Cancel repeated packet labels from the six endpoint occurrences. A nonempty remainder of size two or four cannot have XOR zero by the private-anchor argument. An empty remainder means the three pairs form a triangle on packet labels. A remainder of six means the pairs are disjoint and the six blocks form a K₆ star bank: every block must overlap each of the five other blocks at a distinct anchor, since otherwise it has a private anchor. Conversely that bank has XOR zero, as each shared anchor appears exactly twice. These are exactly the two kinds of three-switch aliases (with the option to exchange shores). No read of the full binary pooled grid can separate these from zero. This classification concerns sums of formal switches; it does not say that all the corresponding changes are feasible together in a cross-packet graph.
