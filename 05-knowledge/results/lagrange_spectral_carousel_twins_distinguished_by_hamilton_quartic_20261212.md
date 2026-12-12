# The two finite spectral carousels have different Hamilton responses

2026-12-12. [The even-order equality classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797053360645999) gives two balanced maximizers at n=2m with m odd: the antipodal-zero carousel A₋, and the doubled odd carousel A₊. The finite **spectral determinant** cannot distinguish them. But the actual expected Hamilton-path count distinguishes them starting at degree four. Normalizing the expectation by the fair expectation, the exact first difference is
```
 F_+(t) − F_−(t) = 2 t⁴ / [(n−1)(n−3)] + O_n(t⁶).
```
Thus the doubled board wins at sufficiently small positive bias at every such order n≥6. At n=6,10,14, it wins coefficientwise and hence at every 0<t≤1. The all-bias comparison at every order remains open here.

## Same entries up to diagonal signs, different open path statistic

Let B be the skew sign matrix of the odd regular carousel on the m pairs, let J₂ be the two-by-two all-ones matrix, and put D=diag(1,−1,1,−1,…). Then A₊=B⊗J₂ and A₋=D A₊ D. Both are balanced: B1=0 for A₊, and D1 sums to zero in each pair for A₋. Consequently they have the same singular values, all principal characteristic minors, and the exact same integral Smith form. This is a stronger indistinguishability than merely tying the top mode.

The [balanced quartic contraction](kaczynski_balanced_hamilton_quartic_monotonicity_and_component_product_20261212.md) gives the common quadratic coefficient M/(n)₂ and quartic coefficient (M²−7W+6P−2J)/(2(n)₄), with d_i=Σ_j a_ij², M=Σ_i d_i, W=Σ_i d_i², P=Σ_ij a_ij⁴, and J=Σ_ij a_ij²⟨a_i,a_j⟩. The two matrices share M,W,P because their magnitudes agree. All off-diagonal row inner products sum to −M by balance. Hence J is −M less the inner products of the ordered missing pairs. The paired rows have inner product +(n−2) for A₊ and −(n−2) for A₋. There are n ordered missing pairs and M=n(n−2), so J₊=−2M and J₋=0. The quartic difference is 2M/(n)₄ as claimed.

More generally, for balanced switches of B⊗J₂ with any skew sign B, if k missing pairs are true rather than opposite twins, the quartic numerator changes by 4k(n−2) after the same denominator convention: the quartic coefficient increases by 4k(n−2)/(n)₄ over the all-opposite switch. The row Gram sum on the zero pairs is the extra datum the spectrum discards.

## Exact finite replay

For ordered Hamilton words, let D[S,last](t) sum products of (1+t a_ij) over the permutations of subset S ending in last. Start with D[{i},i]=1; append j outside S to update D[S∪{j},j] by (1+t a_(last,j))D[S,last]. Summing full-set ends gives n! F(t). Here are the nonzero coefficients of n!(F₊−F₋), in increasing even degrees starting at four:
```
 n=6:   96
 n=10:  115200, 30720, 11520
 n=14:  1219276800, 794787840, 203212800, 8601600, 4888576
```
The replay uses exact integer additions; even the sign-ignoring upper bound n!·2^(n−1) < 2^53 at n≤14. To compute each comparison matrix, put i and j in pair labels floor(i/2), floor(j/2). For unequal pair labels the sign is positive when the forward cyclic gap is 1 through (m−1)/2, and negative otherwise; set intrapair edges to zero. Negate every cross-pair sign between unequal within-pair indices for A₋. The first difference checks the quartic formula in each order. Equality of the spectral determinant and inequality of the finite Hamilton response therefore coexist on the actual two extremizers, not merely on auxiliary cospectral examples.
