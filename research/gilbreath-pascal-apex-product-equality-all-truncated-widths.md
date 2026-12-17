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

## Collar consequence

At n=18 the product lower bound could be saturated at sizes (3,6), but the classification leaves only sizes (1,18),(2,9),(9,2),(18,1). In testing punctured deficit 7, any C+V≤9 with C V≥18 requires sizes 3 and 6 or 4 and 5. The equality pair is directly excluded; the latter requires separate information, so product rigidity alone excludes only the (3,6) case and does not establish the sharp deficit at 18. For an example where it *does* exclude the minimum sum entirely, use n=36: a deficit of 10 forces C+V=12 and C=V=6, which is not an equality pair for n=36. Hence the punctured deficit at width 36 is at least 11. These are local binary-collar restrictions, not a prime-wall theorem.
