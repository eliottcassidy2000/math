# Hepp Appendix B: a finite orbit certificate for the conditional comparison

[Long, *An irreducible counterexample to the Hepp-bound conjecture*, Appendix B](https://hexagonmath.org/pdf/2612.01992v1#page=17) leaves the 107-loop comparison conditional on arithmetic point comparison. This note narrows that input to one bounded list of derivatives. It does not establish the comparison input or rule on the analytic proof of the separate 18-loop result.

Use the paper's data: joint comparison matrix D, Deligne splitting I^{p,q}, involution S=μ(−1), L=(S overline(S))², N=(log L)/4, g(t)=exp(tN). Denote the cleared relation polynomial by R(D)=τ Z(D) U(D)²−V_*(D)². The three blocks are organized as Z=τ¹¹f, U=τ¹⁰⁷a, V_*=τ¹¹³b along the orbit; the Tate entry τ is fixed. Put H(t)=R(g(t)D)/τ²²⁶=f(t)a(t)²−b(t)².

## Bound the degree before taking jets

Deligne's conjugation congruence is stronger than unipotence on the weight associated graded. In a basis adapted to the splitting, overline(S) acts on I^{p,q} by (−1)^q modulo summands I^{r,s} with r<p and s<q: its eigenvector bases are related by precisely that triangular change. Hence S overline(S) has diagonal (−1)^{p+q} with the same strict lower terms; L−1 and therefore N lower weight by at least two. This uses scalar conjugation in the rational Betti frame, not a substitution of F∞ for scalar conjugation.

For a sphere realization of an m-variable cube integral as used in Appendix B, the smooth affine variety has cohomology H^{2m} with weights in [2m,4m]. At most m applications of N survive, so each linear period read on that block is polynomial in t of degree ≤m. Multiplication adds these bounds. The zeta terms in Z have total m=11, the graph factors of U have total m=107, and those of V_* have total m=113; additions of the sector reads do not increase the maximum. Thus deg f≤11, deg a≤107, deg b≤113. In particular
```
deg H ≤ max(11+2·107, 2·113) = 226.
```

## The finite test and the exact missing bridge

By the appendix's reflection, f(1−t)=−f(t) and f is nonzero. It has odd vanishing order at 1/2. Since a,b are nonzero, the orders of fa² and b² there have opposite parity, so H is not identically zero. The first nonzero coefficient at the midpoint is especially simple: it is the leading coefficient of the one of fa² and −b² with smaller order. It can never disappear through cancellation with the other product.

On the other hand, if the periods coincide, R(D)=0. To contradict that equality it is enough to show that it forces the 226 additional orbit coefficients [t^j]R(exp(tN)D)=0 for 1≤j≤226. This is a finite *directional* transfer, not a claim about every relation under every Mumford–Tate element. Equivalently use a comparison germ that contains this one formal trajectory through order 226 in the chosen matrix coordinates; or for this R only, a finite set of jets whose contractions against R determine these coefficients. A single tangent vector at the original point is not enough (e.g. R(x)=x², x=t at zero). For an all-orders transfer via differentiation one needs that differentiation along the vector field preserves the relation ideal, or an actual local orbit contained in the locus.

In the notation of the [cited finite-precision comparison, Theorem 7.6(ii)](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L2830-L2862), the source asserts submersion for moderate graph tuples and appropriate gap representatives under its fixed-data requirements. If applicable to this joint marked object, with the cleared equation holding on the residue low locus, a germ onto the required group supplies more than this finite directional transfer. Establishing applicability and that the residue argument transports the **same** cleared equation, including the Tate matrix coordinate, is still the arithmetic step. This note does not infer it from the theorem's statement alone.

## Arithmetic transport model

If a proposed integral comparison packet realizes these coefficient data over an integral domain with 2 inverted, the same midpoint argument works after reduction at any prime where the first nonzero coefficients of f, a, b at the midpoint stay nonzero and the reflection survives. In that residue chart it proves that the output polynomial H is nonzero, even when all three input orders are positive. This is a sufficient specialization test only: the actual comparison entries and N have not been put into such an integral packet. For an integral matrix model with N nilpotent, ordinary exponential coordinates can be reduced at primes larger than the relevant nilpotence index; alternatively the exact orbit coefficients are the divided-power reads that the gluing must provide. A formal identity test, an integral lifting claim, and an absolute shtuka are separate statements.
