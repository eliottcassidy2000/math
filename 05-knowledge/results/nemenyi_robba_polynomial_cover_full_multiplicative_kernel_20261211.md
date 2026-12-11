# The full multiplicative kernel of a polynomial Robba cover is winding torsion

Combine [the relative multiplicative normal form](https://github.com/eliottcassidy2000/math/commit/a6fe41548b2ef16a45db0e62dcc4d8b2f13e53c8), [Gauss's degree-\(p\) wild norm argument](https://github.com/eliottcassidy2000/math/commit/3d91e9fce27c353357b665bd221f96351728e832), and [the second-digit pole test](https://github.com/eliottcassidy2000/math/commit/0dcc45f26c0e214e7324381cee06e3da82c9dd0a). Use the relative Frobenius fixing \(u\) in the explicit equal-characteristic Robba test germ. Let \(T^{-1}=P(S^{-1})\), with \(P\) monic, nonconstant over \(\mathbb F_p\), of degree \(e\), and with zero constant term. Factor \(P(Z)=P_0(Z^{p^k})\) with \(P_0\) separable, of degree \(d=e/p^k\).

**Theorem.** Pullback is injective on principal multiplicative classes. A principal class with first nontrivial normalized \(u\)-digit \(j\) has first digit \(j'\) upstairs with
\[
 j\le j'\le p^{v_p(d)}j.
\]
In particular, prime-to-\(p\) separable degree preserves the first obstruction exactly, regardless of the preceding purely inseparable factor. On the entire relative multiplicative quotient of units the kernel is precisely the subgroup of residue winding killed by multiplication by \(e\): it is cyclic of order \(\gcd(e,p-1)\). This describes test-germ covers, not the actual solid Habiro chart.

## Norm proof at finite precision

The residue Laurent extension \(\mathbb F_p((T))\subset\mathbb F_p((S))\) for \(P_0\) has degree \(d\). The valuation of \(T\) in the upstairs field is \(d\), giving degree at least \(d\) by ramification, and the equation for \(S^{-1}\) gives at most \(d\). Its derivative is nonzero, so it is separable. Work modulo \(u^N\) in the boundary-integral rings, whose coefficients at this precision are the two residue Laurent fields. The norm is the product over the \(d\) embeddings into a separable closure, coefficientwise in \(u\). It commutes with relative Frobenius: an embedding commutes with \(p\)-th powers on the residue coefficients, while \(u\) itself is not raised to a power. It follows that norming a gauge splitting a pullback through precision \(u^N\) splits the original multiplier raised to \(d\) through that same precision.

Write \(d=p^h d_0\) with \(p\nmid d_0\). For a normalized principal multiplier whose first digit is \(u^j f\), the first possible digit of its \(d\)-th power is \(u^{p^h j}d_0 f^{p^h}\). This digit has nonzero additive normal form: \(f^{p^h}\) differs from \(f\) by a relative additive coboundary on the residue ring, and \(d_0\) is a unit. Thus the \(d\)-th power has depth \(p^h j\). Taking \(N=p^h j+1\) proves the upper bound. The lower bound follows by pulling back the base gauge that trivializes the digits below \(j\). In particular a nonzero principal class cannot disappear upstairs.

The inseparable substitution on the upstairs coordinate acts by an iterate of relative \(\Phi\). Any unit and its Frobenius iterate differ by a gauge ratio (take the product of the earlier iterates). Thus that factor does not change the class or its obstruction depth, which is why the bound uses the separable degree \(d\), not the total degree \(e\).

## Recover the full kernel

The normal form of a general unit records its boundary \(u\)-order, its leading constant in \(\mathbb F_p^\times\), its residue winding modulo \(p-1\), and a principal class. On a sufficiently thin annulus a monic pole substitution has
\[
 T=S^e(1+O(S)).
\]
It preserves the first two invariants and multiplies the winding by \(e\). The positive residue unit \(1+O(S)\) has a \((p-1)\)-st root in \(1+S\mathbb F_p[[S]]\), so removing it by a relative gauge introduces no principal digit. The principal part pulls back injectively by the norm argument. Hence precisely the killed winding rotations form the kernel. For example \(T=S^{p-1}\) kills the entire winding subgroup while retaining all principal classes and preserving their first obstruction depths.
