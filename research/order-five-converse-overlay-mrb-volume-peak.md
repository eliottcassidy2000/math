# Why order five is a genuine peak, and where the three peaks differ

## Converse isomorphism classes: the sharp order-five ratio

Let T_n count unlabeled tournaments, S_n count self-converse classes, and P_n=(T_n−S_n)/2 count distinct converse pairs. Then **S_n/P_n is maximized uniquely at n=5 among n with P_n>0**, where the ratio is 8/2=4. Counting the 4 non-self-converse classes rather than their 2 pairs gives ratio 2 at the same order. At n=1,2,3 there is no denominator.

Here is a structural count, not a labeled-cube census. A tournament automorphism group has odd order: an involution would exchange the endpoints of some arc. In a self-converse case the automorphism group sits with index two in the group of automorphisms and anti-automorphisms. The reversing involutions exist and are conjugate by automorphisms, by Sylow conjugacy (a conjugating anti-automorphism can be turned into an automorphism by composing with one of the involutions). Such an involution has k=floor(n/2) swapped pairs and ε=n mod 2 fixed vertices, since an arc between two fixed vertices could not reverse.

Name each swapped pair by its internal arc i⁺→i⁻, so the endpoint names are intrinsic. Between two pairs the +/+ arc gives a tournament on the k pairs; the i⁺→j⁻ bit is symmetric in i,j and gives an arbitrary graph on those pairs. If present, the fixed vertex gives one arbitrary vertex-color bit on each pair. Conversely these data reconstruct the lifted tournament. Thus S_n is the orbit count of a **tournament overlaid with a binary graph and, at odd n, binary vertex colors**. At k=2 the smaller tournament canonically orders the two pairs: the one cross bit and two color bits give exactly eight classes. The Burnside census and a uniform bound below control larger sizes.

For an odd-part partition λ of n, write z_λ for its usual permutation centralizer size, c(λ) for its number of parts, and o(λ)=Σ floor(λ_i/2)+Σ_(i<j) gcd(λ_i,λ_j) for its unordered-edge orbit count. A permutation fixing a tournament must have odd order. Along each unordered-edge orbit there is one independent orientation choice since no odd-order action can reverse the ends when it returns. Hence
```
T_n = Σ_(λ odd ⊢ n) 2^o(λ)/z_λ,
S_(2k+ε) = Σ_(λ odd ⊢ k) 4^o(λ) 2^(ε c(λ))/z_λ.
```
At n=4,5,6,7 the pairs (T,S) are (4,2),(12,8),(56,12),(456,88). For n≥8, divide the labeled overlay upper bound by the identity contribution to T_n to obtain S_n/T_n≤n!/2^(k(k+ε)). At n=8 and 9 this is strictly below 2/3. Within each parity the bound decreases thereafter, since its two-step ratio is (n+1)(n+2)/2^(n+1) for either parity. Thus no larger order can match n=5. The merged converse quotient at order five has S_5+P_5=10 nodes, not 12.

## An exact reason the two 64-cubes meet at order five

Fix the order-reversing involution of the labels. The cube of its reversing-compatible tournaments has k(k+ε) bits: internal pairs, 2 per pair-of-pairs, and singleton markers. The cube of tournaments carrying the fixed ascending Hamilton path has (n−1)(n−2)/2 bits. The dimensions coincide at **n=5 only** for n≥2. For n=5, the two cubes share a sixteen-point face and admit a bit-splice fixing that face:
- Pinned path edges occur in mirror pairs (12,45),(23,34).
- Nonpath edges comprise the fixed edges 15,24 and the mirror pairs (13,35),(14,25).
- Keep the fixed edges and first bit from each nonpath mirror pair. Move the two nonpath disagreements to the two mirror-compatible path bits (XOR with their fixed forward baseline).
- The inverse pins the path and uses those two recorded deviations to recover the second bit of each nonpath mirror pair.

So this is a reversible gluing of two actual sets of six bits, not an assertion that the two sets of labeled tournaments agree. Also, every tournament automorphism is even, whereas a reversing involution has sign (−1)^k. At order five, where A₅ has order 60, converse therefore fixes each of the two A₅-orbits lying over every self-converse S₅-orbit. This is a genuine role for A₅ in the finite quotient; it is separate from the [binary-axis computation of the Bernoulli constant](https://github.com/eliottcassidy2000/math/blob/75e47903dfa65b38c2d8d70806746628751b9377/research/sixty-minus-one-twelfth-divisor-cycle-icosahedral-dictionary.md).

## MRB and dimensional volume: five marks a different exact turn

Let a_n=n^(1/n)−1, the unsigned term in [Burns's alternating constant](https://oeis.org/A037077). Its maximum is at 3, but its largest adjacent drop is *4→5*. Pair the MRB summands in their natural odd–even blocks; the largest negative block is then *5→6*. To see this, a(x)=exp(log(x)/x)−1 is strictly convex on [5,∞), since (log(x)/x)″=(2log(x)−3)/x³>0 there. Thus adjacent drops strictly decrease from the one beginning at 5. The exact inequalities
```
a_4−a_5 > a_5−a_6 > a_3−a_4 > 0
```
follow, for example, using the rational root enclosures √2∈(1.414,1.415), 3^(1/3)∈(1.442,1.443), 5^(1/5)∈(1.379,1.380), 6^(1/6)∈(1.348,1.349). For the first inequality use 1.414+1.348>2·1.380; for the second use 1.379+1.414>1.349+1.443. The roots satisfy those bounds by integer powering. There is no claim that the value of MRB has been evaluated in terms of a tournament count.

The literal profile f_n=π^(n/2)/(n−2)! peaks at n=3, by consecutive ratio √π/(n−1). **Mark an unordered triangle** among the n labels and use g_n=binom(n,3)f_n. Its ratio is √π(n+1)/((n−1)(n−2)), strictly decreasing for n≥3. It crosses one between 4 and 5, so g peaks at 5. In contrast the actual unit n-ball volume V_n has the two-step ratio V_(n+2)/V_n=2π/(n+2); its odd/even winners are 5 and 6, and V_5/V_6=16/(5π)>1. The arithmetic cutoff, the marked operation, and the geometric comparison are distinct tests.

The [Kurz direction-profile calculation](https://github.com/eliottcassidy2000/math/blob/48a7162da9b518ffd880962742e5d11a13bbb2e4/research/kurz-polycube-direction-deficit-ferrers-variance.md) supplies a separate geometric bridge: at five cells in three axes, the balanced profile is the p²qr exponent vector (2,1,1), and the exact loss to the best unbalanced profile is 5/6. Its universal variance stability bound uses the same centered ramps that give 1/12.
