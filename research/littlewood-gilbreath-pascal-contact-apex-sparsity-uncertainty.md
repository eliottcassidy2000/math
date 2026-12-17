# A marked-apex uncertainty bound for binary two-gap contact

The [two-shore contact code](https://github.com/eliottcassidy2000/math/blob/82a2facddec9943a218e2fa7e770d83b108a564f/research/littlewood-gilbreath-two-gap-contact-pascal-code-top-shell-counts.md) omits the common apex from each edge. For the codeword with that marked apex equal to one, there is an exact obstruction to short edge supports.

Let I be a nonempty downset of a Boolean cube, a a coefficient vector supported on I with a_empty=1, and P its subset zeta transform, also read on I. For the unpunctured support sizes C=wt(a), V=wt(Pa),

```
C V >= |I|.
```

The inequality holds over any field. For a full r-cube the sharp budget is stronger: if at most C coefficients are allowed, the minimum output support is **2^(r−floor(log2 C))** for 1≤C≤2^r. At a product-equality point on a full cube the polynomial is exactly a product of factors (1−x_i) on some coordinate set, including the empty product.

The transform here is the characteristic-two algebraic-normal-form to truth-table map in the Gilbreath application; see [Carlet, Chapter 2](https://www.math.univ-paris13.fr/~carlet/book-fcts-Bool-vect-crypt-codes.pdf). It is not the Walsh Fourier transform: the common apex condition is essential. An unmarked single monomial supported high in the cube violates the product bound.

## Induction for the product

Separate a variable. The lower and upper index slices I_0 and I_1 are themselves downsets, and I_1⊆I_0. Let their sizes be h and t. The slices of the coefficient vector are a_0,a_1 of weights A,B. The lower output is u=P a_0; on the upper slice the output is v=u|_(I_1)+P a_1. Put U=wt(u), V_1=wt(v). Always AU≥h by induction. If I_1 is empty there is nothing else to show.

If the constant coefficient of a_0|_(I_1)+a_1 is nonzero, its weight is at most A+B, so (A+B)V_1≥t. Adding to (A+B)U≥h proves the claim. Otherwise a_1 has nonzero constant coefficient. Then B·wt(P a_1)≥t and wt(P a_1)=wt(v−u|_(I_1))≤U+V_1. Hence (A+B)(U+V_1)≥AU+B·wt(P a_1)≥h+t. The base case is one index.

On the full cube, in the first case equality forces B=0 because U>0. In the second case equality forces V_1=0 because A>0, so a_1=−a_0. Repeat along the dimensions. This proves the stated equality form, and those products attain equality by direct counting.

## The dyadic staircase

On a full r-cube with total coefficient budget C put j=floor(log2 C). The case C=1 is constant; C≥2^r is trivial. In the first case above both output halves have an input with nonzero constant and budget at most C. Each half contributes at least 2^(r−1−j). In the second case at least one of A,B is less than 2^j, since A+B<2^(j+1). If A is that smaller side, U≥2^(r−j) by induction. If B is smaller, wt(P a_1)≥2^(r−j); this, too, is at most the total output weight. The construction uses the product of j factors (1−x_i). The staircase does **not** extend by naively rounding |I|/2^j: on the first five binary indices, 1+x_0+x_2 over F₂ has C=3 and output weight 2, not at least ceil(5/2)=3.

## Consequence for the actual contact code

At binary collar width n, use the initial segment I=[0,n−1] with binary-subset ordering. On the apex-one branch both omitted coordinates are equal to one, so the contact deficit is C+V−2. It is always at least ceil(2√n)−2. At width n=2^r its exact minimum is
```
2^floor(r/2) + 2^ceil(r/2) − 2.
```
Indeed the staircase minimizes C+V at a power-of-two corner, and the balanced coordinate products attain this corner. For example the marked apex-one branch cannot appear below deficit 10 at width 32 or deficit 22 at width 128. Thus many top contact shells come wholly from a homogeneous apex-zero code, not from two independent edge tests. This is a local binary-collar theorem, not an estimate on prime occurrences.

## Equality on every downset: coordinate factorization

The product inequality is an equality precisely when the coordinates split as S and its complement, the downset is a Cartesian product I=K×J along that split, and the function on I is the indicator of the empty K coordinate. Indeed the coefficient vector then has coefficients (−1)^|s| on K×{empty} and no others, while the value vector is supported on {empty}×J. The set S can be chosen to consist of the coordinates appearing as nonzero singleton coefficients; unused coordinates can be dropped.

For necessity, use the same induction. If the upper constant does not cancel, equality forces B=0 (the lower values are nonempty). The upper restricted input must retain all A nonzero coefficients, and both slices must attain equality. Their sets S are the same, since the same coefficient support survives. Their K factors are also the same, since the induction identifies K with that coefficient support. Gluing the two complementary-coordinate factors gives the asserted product.

If the upper constant cancels, equality forces the upper output to vanish and the lower output to be supported inside I_1. In particular a_1=−a_0 restricted. Write the lower equality split as I_0=K_0×J_0 on coordinates S_0 and its complement. The upper support split uses S_1⊆S_0; any coordinate in S_0 outside S_1 is absent from I_1, because otherwise its singleton would survive restriction. The upper slice contains {empty}×J_0 and is contained in I_0, so its complementary factor is precisely J_0. Thus both slices have the same J factor. The new S comprises S_0 plus the splitting coordinate; the function remains an indicator of the empty S coordinate. The empty-upper-slice case just discards an unused variable.

For the prefix I=[0,n−1], write n=2^t w with w odd. The t low coordinates are free. If w>1 all active coordinates of the odd core belong to **one indecomposable factor**. To see that, put m=w−1. For every zero bit i below the most significant bit of m, the mask consisting of i and all set bits of m above i is a minimal forbidden set. It contains the most significant bit. In particular the forbidden set at i=0 gathers **all** set bits of m, since m is even. Every other active core coordinate is therefore connected to that set through a forbidden set. A minimal forbidden set in a Cartesian product must stay on one factor. This proves indecomposability.

Consequently the complete list of equality support-size pairs at width n is
```
(2^j, w·2^(t−j)) and its reverse, 0≤j≤t.
```
For odd widths this gives only (1,n) and (n,1); for width 24 it gives (1,24),(2,12),(4,6),(8,3) and their reverses. At width 24 the last pair is unbalanced compared with (4,6), which is the equality split with smallest sum. This is an exact factorization of a Pascal support budget, not a geometric explanation of a 24-piece tiling.
