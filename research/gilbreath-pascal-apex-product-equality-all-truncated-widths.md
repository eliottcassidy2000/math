# Equality classification on a truncated binary Pascal collar

Extend the [marked-apex product bound](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) from the full binary cube to every width n. Let I_n consist of the first n binary indices, regarded as subsets of digit positions. Let a_empty=1 and f=Pa be the subset zeta read on I_n, over any field. The unpunctured support sizes C,V satisfy C V≥n. Write n=2^v m with m odd. At equality the only possibilities are:

* Choose any subset B of the lowest v digits. Take the polynomial product of (1−x_i) over i in B.
* Multiply the same product by the polynomial supported on I_m in the upper digits whose value on I_m is the delta at zero. Its coefficients are exactly (-1)^popcount(j) for j in I_m.

If m=1 the two options coincide. Thus C at equality is of the form 2^k or m·2^k with 0≤k≤v, and each such form occurs. In particular the two factors of n that sit nearest its square root need not be an attainable equality pair.

## Proof

Split on the *lowest* bit rather than the highest. The lower sliced index set is I_h for h=ceil(n/2), and the upper is I_t with t=floor(n/2). Ignore the trivial n=1 case. The coefficient slices a_0,a_1 have respective support sizes A,B_1. Write u=P a_0 of weight U, and v_1=u restricted to I_t plus P a_1, of weight W.

If the upper slice's constant output is nonzero, then (A+B_1)W≥t and AU≥h. Product equality forces B_1 U=0, hence B_1=0, and then AU=h and AW=t. For n odd, gcd(h,t)=1, so A=1: the polynomial is constant. For n even, the two slices have equal length and the choice is just an equality case a_0 on the reduced index set, independent of the low bit.

If the upper slice's constant output is zero, a_1 has nonzero constant coefficient. Therefore B_1 · wt(P a_1)≥t and wt(P a_1)≤U+W. Since AU≥h, equality in (A+B_1)(U+W)≥AU+B_1 wt(P a_1)≥n forces AW=0, so W=0. Then AU=h and B_1U=t. For odd n, gcd(h,t)=1 implies U=1, so the entire transformed word is the delta at zero. Subset Möbius inversion on the downset gives exactly the displayed coefficients. For even n, W=0 gives a_1=−a_0 on the equal-length slice, so the polynomial is the lower equality case times (1−x_low).

Iterate the even case until the odd core is reached. All listed polynomials attain equality since each sliced factor doubles one support and leaves the other unchanged.

## Two exact collar consequences

For widths n=(2^j+1)^2 with j≥1, the product bound rules out C+V<2(2^j+1). Equality in this sum would require C=V=2^j+1 and equality in the product. But n is an odd square greater than one; the classification permits only the constant and delta at product equality. Thus C+V≥2^{j+1}+3. This is attained by the product of (1−x_i) over the lowest j bits. It uses C=2^j coefficients and outputs one precisely at multiples of 2^j in I_n, giving V=2^j+3. The sharp punctured deficit at this infinite family of odd-square widths is therefore 2^{j+1}+1. At n=81, for example, only deficit 17 or larger can carry apex one.

At n=36 equality at sum 12 would require (6,6), which the classification excludes. The product of the two lowest-bit factors gives the actual contact sizes (4,9). To see sharpness, on the first 32 sites the full-cube bound requires output weight at least 8 for a coefficient budget at most 7. In characteristic two the transform is its own inverse, so any sum≤12 can be oriented to have C≤6. For C≥5 this contradicts V≥8, for C=4 it contradicts CV≥36, and for C≤3 the full-cube bound gives V≥16. Hence the sharp punctured deficit at width 36 is 11 in the contact code. Neither result gives a prime-wall bound.
