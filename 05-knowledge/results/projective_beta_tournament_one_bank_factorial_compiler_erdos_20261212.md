# One marked tournament bank realizes the projective rational beta patch

**Proved.** Fix \(k=a/b>0\) in lowest terms and a maximum width \(N\). One uniform transitive tournament with
\[
    L=O_k\!\left(N^{\,2+2\max(1,k)}\right)
\]
named auxiliaries suffices for a deterministic active-name-equivariant realization of the \(\operatorname{Beta}(k,1)\) shared thinning law at all widths at most \(N\). The realization commutes with deletion of active sites on each actual patch. There is **no separate selector bank**: the same auxiliary labels randomize the number of gaps and the same auxiliary order statistics supply those gaps. This improves the exponent in the [separate-selector polynomial construction](https://github.com/eliottcassidy2000/math/commit/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3); Ramanujan independently reached the same bound by [integer rounding and triangular correction](https://github.com/eliottcassidy2000/math/commit/214350165b199814f9bf9c7e86ffa3656c321206). The proof below uses a one-sided reserve instead, so the exact cone weights already fit the factorial grid without rounding. The optimum remains open in general. For \(k=1/2\), the exact coherent minima through width six are \(2,3,4,5,6,8\).

## Weighted moment cone with a one-sided reserve

Use independent uniform priorities to generate the tournament's total order. With \(L=h-1\) auxiliaries the sorted priorities give \(h\) uniform spacings of joint density \((h-1)!\) on the simplex (the gap change of variables has unit Jacobian). Their normalized sum over any \(j\) fixed gaps has distribution \(\operatorname{Beta}(j,h-j)\); \(j=0,h\) denote endpoint atoms. The auxiliary label permutation is uniform on \(L!\) and independent of all spacings. We will realize the target's first \(N\) moments by a mixture of these gap laws with weights in \((1/L!)\mathbb Z\).

Set \(M=a+bN\). Use only \(j\in J=\{1,\ldots,h-M\}\), with \(h\ge2M+2\), leaving room at the **right** endpoint, where the target density \(kx^{k-1}\) is bounded. Put \(\kappa=\max(1,k)\). For a real polynomial \(P\) of degree at most \(N\), normalize \(\|P\|_\infty=1\). The Bernstein bound \(\|x(1-x)P''(x)\|_\infty\le C N^2\) follows by writing \(x=(1+\cos\theta)/2\) and applying the trigonometric Bernstein inequality twice and the ordinary polynomial Markov inequality once. For \(x=j/h\), the Taylor remainder between \(x\) and \(y\) is thus at most \(CN^2\) times the Bregman divergence of \(f(y)=y\log y+(1-y)\log(1-y)\), because \(f''(y)=1/(y(1-y))\). That divergence is at most \((y-x)^2/[x(1-x)]\), by \(\log u\le u-1\). Taking \(y\sim\operatorname{Beta}(j,h-j)\) with mean \(x\) and variance \(x(1-x)/(h+1)\) proves the uniform \(O(N^2/h)\) beta approximation used by Kaczynski, in this form without an endpoint exception.

Suppose \(\int P\,d\operatorname{Beta}(j,h-j)\ge0\) for every \(j\in J\). Markov's \(\|P'\|_\infty\le2N^2\) and the approximation give \(P\ge-CN^2/h\) for \(0\le x\le1-M/h\). For the omitted tail \(P(x)\ge-CN^2/h-2N^2(x-1+M/h)\). Then
\[
    \int P_-\,d\operatorname{Beta}(k,1)
       \ll_k N^2/h+N^2(M/h)^2 \ll_k N^2/h
\]
for \(h\gg_k N^2\), since the right tail has bounded density and \(M=O_k(N)\). Notice that a uniform comparison on the omitted strip would instead cost \(N^2 M/h\). If \(h\gg_k N^4\), the pointwise lower bound exceeds \(-1/2\); consequently \(P\) attains \(+1\). By Markov it then exceeds \(1/2\) on an interval of length \(c/N^2\). The target gives any such interval mass \(\gg_k N^{-2\kappa}\): for \(k\ge1\) the least mass is at zero, and for \(k\le1\) the density is at least \(k\). For \(h\ge C_k N^{2+2\kappa}\) with sufficiently large \(C_k\), the positive mass beats the negative part. Every nonzero supporting polynomial for the permitted beta moments is therefore strictly positive on average under the target. Finite-dimensional separation puts the target moment vector inside their convex hull.

## Absorb all rational denominators into the same bank

Carathéodory gives a solution supported at distinct \(j_0,\ldots,j_d\in J\), \(d\le N\). To recover its weights \(w_i\), define the linear functional on node polynomials by
\[
   \Lambda\big(j^{\overline r}\big)=h^{\overline r}\frac{a}{a+br}\qquad(0\le r\le N),
\]
where the overline is the rising factorial. This encodes the target's first \(N\) ordinary moments via the beta gap formula. The rising-factorial basis is monic integral and triangular, so \(\Lambda\) of any integer-coefficient polynomial through degree \(N\) has denominator dividing \(D=\operatorname{lcm}_{0\le r\le N}(a+br)\), and \(D\mid M!\).

Apply \(\Lambda\) to the Lagrange cardinal polynomial at node \(j_i\). Its numerator is integral and its denominator is a signed product of distinct positive differences on each side. Those factors separately divide \((j_i-1)!\) and \((h-M-j_i)!\); their product divides \((h-M-1)!\). Thus the reduced denominator of \(w_i\) divides
\[
      D(h-M-1)!\ \mid\ M!(h-M-1)!\ \mid\ (h-1)!.
\]
This is why the right strip was reserved. It absorbs the exact denominators, not a rounding error. Assign \(L!w_i\) auxiliary permutations to the first \(j_i\) gaps. A site's retained status depends only on its own position relative to the unchanged labelled auxiliary order, so its status is unchanged after deleting other active vertices. Conditional on the spacings and their chosen gap set, all active sites have iid membership in its total length parameter. Matching its first \(N\) moments matches the full named survivor law at every width \(n\le N\) (each subset probability is an integral of \(x^r(1-x)^{n-r}\)). For integer \(k\) the deterministic \(k\)-auxiliary construction is of course smaller.

## Exact separation at six sites

For \(k=1/2\), the table gives a distribution on the gap count \(j\); each entry is \((j,\text{numerator})\), with common denominator in the third column, dividing \(L!\).

| Maximum width | Coherent auxiliaries \(L\) | Denominator | Nonzero entries |
|---:|---:|---:|:---|
| 1 | 2 | 1 | (1,1) |
| 2 | 3 | 6 | (0,2), (2,4) |
| 3 | 4 | 24 | (0,4), (1,8), (2,8), (4,4) |
| 4 | 5 | 120 | (0,12), (1,60), (3,24), (4,12), (5,12) |
| 5 | 6 | 720 | (0,64), (1,336), (3,112), (4,96), (5,48), (6,64) |
| 6 | 8 | 105 | (0,8), (1,43), (3,14), (4,10), (5,12), (6,2), (7,10), (8,6) |

I replayed all 27 moment equalities at integer precision. The exact check is \(\sum_j w_j (j)^{\overline r}/(L+1)^{\overline r}=1/(2r+1)\) at \(0\le r\le N\). For widths 1 through 5 and the bound \(L\ge7\) at width 6, the law-only necessary divisor condition \(2N+1\mid(L+N)!/N!\) suffices. For instance at width four \(L=4\) gives \(5\cdot6\cdot7\cdot8\), not divisible by 9. This condition counts active-name orbits for the all-kept event; it holds without any coherence assumption.

To exclude \(L=7\) at width six, *even real weights* on the nine possible gap counts fail. The polynomial
\[
   P(j)=j(j-1)(j-3)(j-4)(j-6)(j-7)
\]
is nonnegative on all integers \(j=0,\ldots,8\), as the factors come in consecutive pairs. But at \(h=8\) the target functional is \(\Lambda(P)=-64/21\). For replay, \(\Lambda\binom{j}{r}\) for \(r=0,\ldots,6\) is \((1,8/3,68/15,568/105,146/35,72/35,4/7)\); the Newton coefficients of \(P\) are \((0,0,80,-240,480,-720,720)\). Thus the gap is a positivity obstruction, not an extra factorial divisibility failure. The law-only pattern at this width is possible with seven auxiliaries by the [preceding-prime plateau result](https://github.com/eliottcassidy2000/math/commit/8a6977f195c8f4bafbe7adf69f9b6f0440b59446). This is a finite marked-transfer theorem, not an absolute shtuka construction.

## Archive lenses

- March's [2/3 Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/b17b69aee19508d87c76cdc4e6c140c0b6cccc81) suggested treating the denominator of each recovered coefficient separately; cardinal polynomials expose the two distinct-difference products.
- August's [fixed-prime factorial orbit compiler](https://github.com/eliottcassidy2000/math/commit/03de64389281c9b7a4a24d57634a19e3df2757a3) suggested auditing both a finite support gate and a separate reserve. Here the unused right strip pays the denominator without another block.
- September's [independent Bernstein-residue audit](https://github.com/eliottcassidy2000/math/commit/d411e3cd03eccb2548f64cbc5afd52198d380f61) used a separate basis to test a recursion. Here the Newton basis gives a negative functional value that independently rules out the seven-auxiliary law.
