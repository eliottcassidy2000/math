# Projective tensor erasures: every rank over any field

The [nested-slice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/326d80a39c9012d634cc80ebb79bff353db19659/abstract-concepts/pascal-erasure-extremizers-nested-slices.md) gives a binary parity-bank test. Replace the three binary reads by any s≥3 different points of a projective line over a field F (in particular s=q+1 over F_q, allowing the point at infinity). A point is a nonzero coordinate functional on F², up to scalar. Take n tensor copies, giving s^n reads of a 2^n-dimensional source. Erase a set of cells and measure the dimension of the ambiguity left by its complement. The least number of erased cells that hides at least r directions is
\[
 D_n(r)=\sum_{0\le j<r}(s-1)^{n-\operatorname{popcount}(j)} .
\]
The general weight problem is classical (see [Wei–Yang](https://zenodo.org/records/1260631/files/article.pdf?download=1#page=9)); here the emphasis is a direct proof and a field-independent recursive equality test for this projective read model.

Let u=s−1 and K=2^(n−1). For each r, along *any* axis every optimal support has exactly one of the following descriptions. Choose a coordinate direction, a pair a≤b≤K with a+b=r, and nested optimum subspaces A⊆B of dimensions a,b in the smaller bank. The chosen slice is supp(A); all the others are supp(B). The allowed rank pairs are exactly those with D_(n−1)(a)+u D_(n−1)(b)=D_n(r). Conversely every such nested pair glues. If a=b, the direction choice does not matter. Optimal support means union of nonzero coordinates of a subspace of rank r; erasing that support cannot hide more than r, by the strict increase of D_n.

## Projection and gluing

For an r-subspace W, order its projections to the s slices by dimension r₁≤r₂≤···≤r_s. Any two projections determine a vector, so r₁+r₂≥r. Choose b=min(r₂,r), a=r−b. Then a≤r₁ and a≤b; support is at least D(a)+uD(b), with D=D_(n−1). Conversely if optimal subspaces are available in a single nested flag, any a,b can be attained: choose a basis of the last F² so the distinguished direction reads x and all the other directions read αx+βy with β≠0. Take x∈A, y∈B independently. Their projection spaces are A and s−1 copies of B.

At equality all projection dimensions hit their lower bounds and all supports are optimal, since D is strictly increasing. Use the smallest two projections as coordinates. The joint image has dimension a+b=r and is therefore the entire product A×B of those projections. A third form is a nontrivial combination of both, whose image A+B must have dimension b. Thus A⊆B, proving the necessity on every slicing axis. This argument works for a=0 or r=0 as well.

## Why reading the binary digits gives the minimum

Write F_t(h)=Σ_(0≤i<h) t^popcount(i), for t>0. For 0≤a≤b,
\[
 F_t(b+a)-F_t(b)\le t F_t(a)\quad(0<t\le1),
\]
with the inequality reversed for t≥1. Induct on a, with a=0,1 immediate. Split the interval into even and odd indices and divide the indices by two, multiplying the odd weights by t. For b even or a even, both resulting starts are at least their lengths, and induction bounds the sum by tF_t(ceil(a/2))+t²F_t(floor(a/2)) in the stated direction; that sum equals tF_t(a). For b>a both odd, the two half-lengths are exchanged, which only strengthens the directional bound since the longer-prefix sum is larger and t²−t has the indicated sign. For b=a=2j+1, the even half starts at j+1 with length j; the odd half starts at j with length j+1. Use induction on the first j terms of each and add the last odd-half term t·t^popcount(j). This gives tF_t(2j+1) in the same direction.

With t=1/u apply this to D(a)+uD(b) when r≤K: it is at least uD(r), attained by (0,r). When r>K set x=K−b≤y=K−a. Complementing the n−1 bits gives D(K)−D(K−h)=F_u(h), and the reversed inequality at u shows that (r−K,K) minimizes. Thus
\[
 D_n(r)=
 \begin{cases}
 uD_{n-1}(r),&r\le K,\\
 uD_{n-1}(K)+D_{n-1}(r-K),&r>K.
 \end{cases}
\]
The starting weights in zero axes are (0,1). This proves the formula by induction and constructs the required nested flag: keep x=0 and grow y until full, then grow x while leaving y full. Each jump of the formula is positive. The recurrence takes O(n) arithmetic operations with precomputed s^i.

## Power-of-two ranks are exactly boxes

If r=2^j, the only extremal shapes are j free axes and n−j axes with one omitted direction each. There are binomial(n,j)s^(n−j) labelled masks, each of size s^j u^(n−j).

To see strictness, suppose 0<a<r/2 and a+b=r≤K. The interval [r−a,r) lies in the second half of [0,r). Its F_t-weight at t=1/u is t times the suffix weight of length a in [0,r/2). On h=j−1 bits, the normalized prefix mass is Pr(X<a) for independent digits with probability p=t/(1+t)<1/2 of a one. The normalized suffix mass is Pr(Y<a) for digits with probability 1−p, by reflection. Couple corresponding digits with the same random uniforms, giving X≤Y, strictly across any nontrivial threshold with positive probability: take every uniform in (p,1−p). The suffix mass is therefore strictly smaller than the prefix mass. Only (0,r) or (r/2,r/2) can be optimal (the latter requires j≥1); use the nested-slice characterization and induction. Full rank is the whole box.

## Independent finite check and limits

Enumerate the reduced row echelon forms of subspaces in F_p^4. For each pivot set, enumerate all entries to the right of each row's pivot in nonpivot columns; take the union of nonzero outputs at pairs of forms (1,t), (0,1). Minimize per rank and count distinct optimal supports. This checks every subspace at n=2 in these fields:

| p | subspaces | weights for ranks 0..4 | optimal masks for ranks 0..4 |
|---|---:|---|---|
| 2 | 67 | 0,4,6,8,9 | 1,9,6,9,1 |
| 3 | 212 | 0,9,12,15,16 | 1,16,8,16,1 |
| 5 | 1120 | 0,25,30,35,36 | 1,36,12,36,1 |
| 7 | 3652 | 0,49,56,63,64 | 1,64,16,64,1 |

Example: with five hidden directions among 16 inputs, the binary three-direction bank costs 44 of 81 reads, while the four-direction bank over F₃ costs 117 of 256. The ternary extension is a linear encoding, not a reduction of integer absolute differences modulo three: |a−b| mod 3 still depends on the sign of a−b. It therefore does not prove a Gilbreath height estimate. Also compare the binary [previous weight profile](https://github.com/eliottcassidy2000/math/commit/f78703745df793e6c019208b83f02148d0eddb0e) and [full binary equality proof](https://github.com/eliottcassidy2000/math/blob/80a3ab5f93f6cceba869a3a416c78a70152bcb1b/research/fermat_pascal_tensor_every_minimum_erasure_mask_20261213.md).
