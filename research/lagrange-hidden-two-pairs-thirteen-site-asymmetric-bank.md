# Thirteen names admit a nonsymmetric exact cut bank

The [certified 13-name optimum](https://github.com/eliottcassidy2000/math/blob/1c2c8c6d1c883481555b66c1c14cd6145368a95e/research/erdos-two-hidden-pair-banks-size-11-through-40.md) has relative distance 189/754 and supports only smaller-side sizes 3,4,6. A symmetric attaining bank has 42,56,47 copies per cut in those strata, respectively, length 132,704. Unlike [eleven names](https://github.com/eliottcassidy2000/math/blob/b24018825b7aff239409c6626d7eac2f7f4f0cf1/research/lagrange-hidden-two-pairs-eleven-site-rigidity-handoff.md) and the newly settled twelve-name case, thirteen has **different integer attaining banks at that same length**.

For a cut S with site indicators x_i and k=|S|, define
```
u(S) = (-1)^k ((13-2k)^2-9) (x_1-x_2)(x_3-x_4)(x_5-x_6).
```
The polynomial multiplying parity changes sign under complement, as does the full parity of 13 labels. Thus u(S) is defined on cuts modulo complement. It vanishes if the smaller side has size 0,1,2 because all three named pairs must split for the product to be nonzero. It vanishes at smaller-side size 5 by the radial factor. On the three allowed strata its magnitude is bounded by 40,16,8, respectively, strictly below the symmetric copy numbers. Adding or subtracting u therefore gives nonnegative integer multiplicities. For example S={1,3,5} and S={2,3,5} get opposite changes of magnitude 40.

The multilinear degree of the polynomial multiplying parity is at most five. Multiplying by full parity sends each Walsh character of weight at most five to its complementary character of weight at least eight. Each separating indicator in the model depends on at most eight sites in general, but it has Fourier degree at most eight; the weight-eight component must also be checked. If two matchings use all eight different names, their “neither answer fires” product is `(1+χ_a)(1+χ_b)(1+χ_c)(1+χ_d)/16` for disjoint a,b,c,d; all other terms in separation have weight at most six. Since u can meet the weight-eight term, this first version preserves all comparison types on at most seven names, not necessarily the fully disjoint case. For fully disjoint matchings the symmetric slack is enough, as verified below.

A sharper check: for the eight-site support T the only possible Fourier contribution to u is on the complementary five vertices. In the ordinary multilinear polynomial the degree-five monomials come from the quadratic term 8 times products on two additional distinct sites, multiplied by the three signed pair differences. They vanish if the complementary set contains both sites of any of the three named pairs: the two choices cancel, and if it contains neither, no choice exists. When the complementary set contains exactly one site of each pair, the coefficient is ±8. Thus the unnormalized Walsh average on the cube is at most 8/32=1/4 in magnitude at such a character. The separating indicator for the disjoint family multiplies that coefficient by −1/8 (twice the product term). Summing over cuts modulo complement multiplies the resulting absolute average by 2^12, so the change in any such distance is at most 128.

For completeness the symmetric bank's separation count for the fully disjoint type is computed by its component polynomial and equals at least 128 above the minimum; the following replay makes the slack check independent of the Fourier calculation.
```python
from math import comb
n = 13
def coeff(sizes,k):
    d = n-sum(sizes)
    out = 0
    for m in range(1<<len(sizes)):
        j = k-sum(a for i,a in enumerate(sizes) if m>>i&1)
        if 0<=j<=d:
            out += comb(d,j)
    return out
D = sum(c*2*(coeff((2,2),k)-coeff((2,2,2,2),k))
        for k,c in ((3,42),(4,56),(6,47)))
assert D - 132704*189//754 >= 128
```
All tight distances remain unchanged; the nonconstant perturbation has zero total mass. This explicitly breaks labeled rigidity, without asserting any new lower bound on the length of an attaining bank. The named pairs in the perturbation are a true three-pair interaction: a low-degree comparison cannot see it unless it touches all eight distinguished sites of the complementary Walsh term.
