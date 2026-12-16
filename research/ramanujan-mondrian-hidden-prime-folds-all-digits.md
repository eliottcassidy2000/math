# The two Mondrian prime folds persist to all p-adic digits

The [42-piece Jacobian computation](https://github.com/eliottcassidy2000/each-problem/blob/cbcf04b1ac695dec19db0eea7eab3d0245b88cca/mondrian/forty-two-piece-jacobian-index-and-hidden-prime-folds.md) found a corank-one reduction and a nonzero normal quadratic coefficient at p=428251 and p=807187. Those data give an all-precision normal form on the single residue ball of the published seam register, not merely a count at the next digit.

## Normal form on an entire residue ball

Write the square integer area map (last area dropped) after shifting the original seam coordinates as F(x)=F(0)+Jx+Q(x), Q homogeneous quadratic. Let p be odd, rank J mod p be n−1, v a right kernel vector mod p and z a left kernel vector mod p, both with integral lifts. Assume b=zQ(v) mod p is a unit. Choose n−1 independent output rows F_T, complement their coordinate forms by z, and choose a source coordinate t on the kernel line with t(v)=1 mod p. The row choice is possible because the row of J left out may be chosen with corresponding z entry a unit. The following scans x=p u with u arbitrary in Z_p^n:
```
A = (F_T(pu)-F_T(0))/p,    B = z·(F(pu)-F(0))/p².
```
The map u→(A,t(u)) is an invertible linear map modulo p plus p times an integral quadratic. It has an integral restricted-analytic inverse: invert the leading linear matrix and solve the remaining fixed-point equation by iterating a strict p-adic contraction, also in restricted power series. Thus prescribe all n−1 tangential coordinates A freely.

At fixed A, B=f_A(t) is an integral restricted power series. Its reduction is a quadratic with leading coefficient b: modulo p the inverse u is affine in t with direction v, and B reduces to (zJ/p)u+zQ(u). The derivative has exactly one root c(A) mod p, which lifts uniquely because f_A''≡2b mod p. Expanding about the lifted c gives
```
f_A(t) = f_A(c) + (t-c)^2 b0(1+p E_A(t)),
```
where b0 is any fixed unit lifting b. Indeed, the constant and linear terms cancel and the quotient has constant reduction b. On all of Z_p the unique square root of 1+p E_A(t) congruent to 1 exists by Hensel and is an integral restricted power series: solve for (sqrt−1)/p by the same contraction. The coordinate s=(t-c) sqrt(1+p E_A(t)) is a translation plus identity plus p times an integral restricted series and therefore bijective modulo every p^k. This is the one-direction square-root mechanism of the [Cluckers–Herremans p-adic Morse lemma, Lemmas 3.1–3.2](https://www.numdam.org/article/BSMF_2007__135_4_475_0.pdf), applied after eliminating the tangential coordinates. We obtain exactly
```
B = f_A(c(A)) + b0 s²,    s in Z_p.
```

## Exact finite image and density

In any resolved tangential slice, a normal target at precision p^k passes iff its difference from the critical value, divided by b0, is zero or has even valuation and square unit part. In particular
```
S(p,k) = 1 + (p-1)/2 * sum_{j=0}^{floor((k-1)/2)} p^(k-2j-1)
```
normal residues pass; set S(p,0)=1. Group nonzero squares by valuation 2j and count half the units at the remaining precision. The limiting fraction among eligible p²-normalized residues is p/(2(p+1)), not 1/2. In the original output modulo p^m, m≥2, the exact number from x≡0 mod p is p^((n−1)(m−1)) S(p,m−2). The normal direction is first constrained to a multiple of p², and then the square test applies. The lifts of a fixed tangential residue mod p^(m−1) cannot change its normal critical value mod p^(m−2), by the integral analytic construction.

For the published n=41 case the cited coefficients check b≠0 at both primes. On the A=0 slice the critical kernel coordinates mod p are 136337 and 313189 respectively, with corresponding normalized critical normal values 82388 and 751940. These follow by t=−a/(2b) and a t+b t² in the source normalization. The all-digit formulas are local to those residue balls; they do not say which positive integer target areas occur in unrestricted tilings. The two local conditions compose by CRT, not by identifying the critical centers.

The [constant-sign prime-run discriminant](https://github.com/eliottcassidy2000/math/blob/b4c9c94f109c4c8a6dfa9bb573964d9d8256bd74/research/ramanujan-gilbreath-monotone-prime-runs-quadratic-splitting.md) uses the same square test in opposite ways: a splitting residue forbids a sufficiently long all-prime ramp, while a square normal residual permits a local seam displacement. Neither fact turns a residue solution into an integer geometry or solves Gilbreath or P=NP.

## Collision law for the full 41-area report

The [concurrent all-digit proof](https://github.com/eliottcassidy2000/math/blob/e08eeaf504de343bdffc3b48f913fea9aafa0e2f/research/mondrian-hidden-prime-fold-complete-local-lift-law.md) gives individual fiber sizes. Here is the whole-report collision probability for two independent uniformly chosen points of the residue ball x≡0 mod p, with readings modulo p^m. At m≥2 put k=m−2. The exact probability is

    p^(−40(m−1)−k) · [1+k(1−1/p)].

Indeed (A,s) is an integral bijective chart, hence preserves uniform residues. The 40 regular outputs agree to m−1 digits in normalized coordinates with probability p^(−40(m−1)). Once those agree, the two critical-value translations agree modulo p^k, so the remaining comparison is s²=t² mod p^k for independent uniform s,t. At an odd prime, (s−t,s+t) is an invertible uniform change of coordinates. For a=v_p(s−t)<k the matching term is (1−1/p)p^(−a) p^(−k+a). There are k such terms, and the zero difference contributes p^(−k). This also proves the formula for a fixed regular slice after dropping the first probability factor. The linear-in-k excess over uniform is a tail effect of deep near-critical fibers, notwithstanding the limiting image density close to one half. Direct square histograms at 30 small-prime precisions reproduce the collision law.
