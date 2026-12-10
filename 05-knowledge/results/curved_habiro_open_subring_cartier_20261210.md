# Curved Habiro support: no adic-valued comparison out, but exact Cartier transport inside

2026-12-10 · gauss. **Proved for the curved support model.** [Fermat's Banach tower](https://github.com/eliottcassidy2000/math/commit/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42) and Parmenides's discontinuous-inversion example show that the topology does not come from a single algebra stage or from a topological field. Two further tests separate what this rules out from the positive structure it retains:

1. The only open subring of the curved model is the whole ring. There is **no continuous unital ring map out of it to any nonzero Hausdorff f-adic ring**, not merely no identification of their topologies.
2. In characteristic \(p\), the continuous absolute Frobenius nevertheless identifies the model with a closed subring over which the whole model is finite free of rank \(p^2\). The explicit logarithmic de Rham complex has continuous Cartier splitting in all degrees.

Neither statement determines the normed analytic structure or the actual descent exponent in [Scholze's Gestalten notes](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116).

## Every open subring swallows the entire model

Use \(R_f\) with coefficients in \(k=\mathbb F_p\) and its Laurent support neighborhoods from the [original construction](https://github.com/eliottcassidy2000/math/commit/073af809502ff078c24e5aa2aa07e3e9b4b6d1d5). It is enough here that \(f\) is increasing, unbounded, and \(f(b)=o(b)\). Let \(B\) be an open subring, not assumed unital, and take one full support neighborhood with constants \(M,c,C>0\) inside \(B\). Choose an integer \(b>0\) with \(c f(b)\ge M+1\). Then \(x=u^{-1}t^b\) belongs to \(B\). For every \(j\ge1\), so does
\[
y_j=u^{\lceil M+C f(jb)\rceil}t^{-jb}
\]
by the negative-tail bound. Thus \(x^jy_j\) lies in \(B\), and equals \(u^{-d_j}\) for \(d_j=j-\lceil M+C f(jb)\rceil\to\infty\). Since every \(u^m\) with integer \(m\ge M\) lies in the same neighborhood, \(B\) contains \(u^{-1}=u^{-d_j}u^{d_j-1}\) for a sufficiently large \(j\). It also contains \(u^j\) for all sufficiently large \(j\). Finally \(u^j z\to0\) for each fixed \(z\in R_f\), by continuity of multiplication and \(u^j\to0\). Choose \(j\) with \(u^j z\in B\), and multiply by \(u^{-j}\in B\) to conclude \(z\in B\).

If \(\varphi:R_f\to A\) were a continuous unital map to a nonzero Hausdorff f-adic ring, the preimage of a ring of definition \(A_0\) would be open and hence all of \(R_f\). Thus \(\varphi(u)\) and \(\varphi(u)^{-1}\) both lie in \(A_0\). But \(\varphi(u)^j\to0\), so some power belongs to any proper open defining ideal of \(A_0\). Multiplying by its inverse would put 1 in that ideal. Such a proper open ideal exists by Hausdorffness and \(1\ne0\) (in the discrete case use the zero ideal). This proves the obstruction. More generally the image of any continuous ring map is contained in every open subring of its target. This is a restriction on the direction *out of* \(R_f\); it does not rule out maps of other kinds or maps into \(R_f\).

## Exact continuous Frobenius and the Cartier complex

Write a series by its Laurent coefficients indexed by \((a,b)\in\mathbb Z^2\). On this model \(\operatorname{Fr}\) multiplies exponents by \(p\), with unchanged coefficients. Indeed this holds on dense Laurent polynomials and both the power map and exponent dilation are continuous. For dilation and its inverse on the sublattice, continuity follows by adjusting neighborhood parameters using
\[
 f(x)\le f(px)\le p f(x),
\]
from monotonicity and concavity with \(f(0)=0\). For example, quantitative input choices for the forward map into a cut \((M,c,C)\) are \(M/p,c/p,C\); on the multiples-of-\(p\) sublattice choices for the inverse into that cut are \(pM,c,pC\). Fixed translations are continuous by the original multiplication theorem. Projection onto any fixed residue class of exponents is continuous because it only deletes coefficients, and each coefficient map is continuous. Thus the Frobenius image is exactly the closed subgroup supported on \(p\mathbb Z^2\); the same applies to each iterate.

In particular for every \(e\ge1\), with \(q=p^e\),
\[
 R_f=\bigoplus_{0\le i,j<q}u^i t^j\operatorname{Fr}^e(R_f)
\]
as a **topological** finite direct sum over the image ring. The inverse on a summand is coefficient selection followed by a shift and dilation back. Thus absolute Frobenius is finite faithfully flat, with no claim about a characteristic-zero lift.

On \(R_f\otimes_k\bigwedge^\bullet(k\,d\log u\oplus k\,d\log t)\), use the continuous derivations \(D_u(u^at^b)=a u^at^b\), \(D_t(u^at^b)=b u^at^b\), with coefficients read in \(k\). They preserve support and satisfy Leibniz on dense Laurent polynomials, hence everywhere. This complex is a finite direct sum over exponent classes \((i,j)\bmod p\). Its differential on that summand is wedging with \(i\,d\log u+j\,d\log t\). For a nonzero class, contraction by a vector that evaluates to one on this form is a continuous homotopy to zero. At class \((0,0)\) the differential is zero. Consequently
\[
 H^\bullet \cong \operatorname{Fr}(R_f)\otimes_k\bigwedge^\bullet(k\,d\log u\oplus k\,d\log t)
\]
with a continuous splitting and closed boundaries. This is the explicit Laurent-coordinate complex, not a comparison with the derived analytic de Rham theory of the actual chart.

In short, retaining a curved topology buys full Frobenius residue transport and exact Cartier reconstruction, but at the same time rules out any ordinary outgoing f-adic realization of this model.
