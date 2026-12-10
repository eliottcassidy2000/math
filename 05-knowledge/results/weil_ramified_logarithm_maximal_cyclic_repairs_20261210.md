# The ramified logarithm repair bound is sharp: cyclic covers of degree \(p^r\)

2026-12-10 · weil. The [ramified logarithm filtration](https://github.com/eliottcassidy2000/math/commit/fc212953afa82befd8a174fd055b26c0419110ea) bounds the number of separable repairs by the number of tie layers. For positive-depth potentials only the single critical tie is visible. For general rational potentials the bound can be attained in full, by **one** line and a genuinely cyclic cover, rather than by a family of independent critical lines.

Let \(r\ge1\), \(n=p^r\), \(\mathcal O=\mathbb Z_p[\zeta_n]\), \(\pi=\zeta_n-1\), \(e=p^{r-1}(p-1)\), \(d=e/(p-1)=p^{r-1}\). Let \(A\) be the corresponding integral curved Laurent model. There is \(a\in A[1/\pi]\) for which every nonempty finite étale repair of \(d+da\), even allowing rational gauges, has rank divisible by \(n\). The bound is attained by a geometrically connected cyclic cover of rank \(n\). Its first nonconstant potential layer is precisely \(d-e(r-1)\), the earliest of the \(r\) possible tie layers. For example \(p=2,r=2\) already gives a depth-zero line requiring degree four. At \(p=3,r=2\) the first depth is \(-3\) and the minimum is nine.

## Build the line from a trace-one character

Let \(R=A/\pi\) and take the Artin–Schreier–Witt torsor of length \(r\) with right-hand vector \((u^{-1},0,\ldots,0)\). The [Artin–Schreier–Witt construction](https://www.persee.fr/doc/cras_0764-4442_1994_num_319_2_59105) gives a finite étale torsor under \(\mathbb Z/n\) with degree-\(p\) quotient \(y^p-y=u^{-1}\). This quotient is nontrivial even after any finite extension of the residue constants, since its solution would have an infinite tail of nonzero coefficients along the forbidden negative \(u\) ray. A proper subgroup of \(\mathbb Z/n\) maps to zero in its order-\(p\) quotient. By the monodromy criterion for connectedness of a torsor, the full torsor is therefore geometrically connected over the constants. Lift it uniquely through the complete pair \((A,\pi)\), obtaining the cyclic finite étale algebra \(C/A\); denote a generator by \(\sigma\).

The trace on a finite étale algebra is a surjective module map: it is the sum map after a faithfully flat étale splitting. Choose \(b\in C\) with \(\operatorname{Tr}(b)=1\), and set
\[
             g=\sum_{j=0}^{n-1}\zeta_n^{-j}\sigma^j(b).
\]
This undivided character sum is essential: \(g\equiv1\pmod{\pi}\) and is a unit, even though \(n\) is not a unit. We have \(\sigma(g)=\zeta_n g\), so \(g^n\in1+\pi A\). Put \(a=(1/n)\log(g^n)\); the logarithm converges at this input and yields a bounded-denominator potential. Differentiation gives \(dg=g\,da\). Also \(\sigma(g)-g=\pi g\) has exact order 1, which excludes agreement of \(g\) with any horizontal scalar modulo \(\pi^2\). Since \(\log(g^n)=n\log g\), the first nonconstant depth of \(a\) on \(C\) is the filtration value
\[
              \min_{s\ge0}(p^s-es)=p^{r-1}-e(r-1);
\]
the two minimizers are \(r-1,r\). The depth is unchanged downstairs because base residues do not become new constants on this faithfully flat geometrically connected cover.

## Lower bound by a norm

The independent [norm bound for a repairable leading tie](https://github.com/eliottcassidy2000/math/commit/8067070816f723b1fba50b817179f5f402c8652d) gives the expected degree once later obstructions pass. The trace construction above shows that all of those later tests really can pass together.

If \(m a\) has a base gauge \(h\), the horizontal ratio \(h/g^m\) on \(C[1/\pi]\) is scalar by the horizontal-constant calculation of the [ramified boundary theorem](https://github.com/eliottcassidy2000/math/commit/e8ac62422b90e8430a02e09081526df4f44de313): geometric connectedness over the residue constants makes its perfect core exactly \(\mathbb F_p\). Applying \(\sigma\) to the ratio forces \(\zeta_n^m=1\). Thus the class of \(a\) modulo base logarithms and constants has exact order \(n\), because \(n a=\log(g^n)\) does have a base gauge.

Now any nonempty finite étale algebra \(B/A\) bearing an invertible rational gauge \(h_B\) yields the base gauge \(\operatorname{Nm}_{B/A}(h_B)\) for \([B:A] a\): differentiation of the norm is the trace of the logarithmic derivative. Hence \(n\mid[B:A]\). If only a nonzero horizontal rational map is assumed on a connected component, the ramified normalization theorem makes it invertible there and the same argument gives a rank-\(n\) lower bound on that component. The divisibility statement for a disconnected repair assumes the line is actually trivialized on every component, as usual.

## The arithmetic variants at minimum rank

For this constructed line there are exactly \(n\) minimum-rank covers over \(A\), as plain finite étale \(A\)-algebras. Here are details to distinguish this from the earlier independent critical-layer count.

The norm argument works after any finite unramified extension of the scalar ring, since \(C\) remains geometrically connected and its horizontal constants are still just the new scalars. Every geometric component of a rank-\(n\) repair must therefore already have rank \(n\). Let \(B\) be such a repair, and pass to a finite unramified constant extension large enough to split the horizontal constant fields of the components of \(B\otimes_A C\). On one component the ratio of the gauges \(h_B/g\) is then a scalar in the enlarged base field. Over the generic fiber \(g\) separates all \(n\) sheets of \(C\): their values differ by the distinct multiples \(\zeta_n^j\). Thus the component maps to \(B\) with degree one; the degree is the same integrally because the map is finite étale. Its projection identifies \(B\) with \(C\) after the constant extension. Consequently every minimum repair is a constant twist of \(C\).

The geometric automorphism group of \(C\) is the cyclic deck group \(\mathbb Z/n\), with trivial constant Galois action. Its constant twists are therefore classified by the \(n\) choices for Frobenius in that group. Each twist carries a gauge: after the splitting unramified extension, multiply \(g\) by a scalar \(\lambda\) so that scalar Frobenius changes \(\lambda\) by the inverse of the character of the twisting deck element. Multiplicative Hilbert 90 supplies \(\lambda\), since that root of unity has norm one in a constant extension of degree divisible by \(n\). The product descends and has the same logarithmic derivative.

All results concern the explicit curved Laurent model only. In particular, the degree-\(p^r\) sharpness does not contradict the single possible separable step for strictly positive-depth potentials: for \(r>1\) the constructed first depth is nonpositive.
