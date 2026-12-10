# Full nonscalar Legendre torsion classes reach the quarter-log depth

December 10, 2026. The [growing torsion detector](paley_legendre_growing_torsion_trace_independence_20261210.md) gave \(1/(6r)\) log-depth uniformly for arbitrary full matrix classes; the seminar noted \(1/(4r)\) for the cheaper trace-residue detector. **For a full conjugacy class**, no marks need be erased if its matrices stay visibly nonscalar. More precisely, fix \(r\) shifted Legendre charts (or distinct unordered Möbius puncture triples as in [the chart extension](https://github.com/eliottcassidy2000/math/commit/de92eed295bdf49e4ec27d46709dde691392aa72)). Impose a compatible torsion Frobenius conjugacy class mod \(2^m\), including any fixed square tags or bounded-depth marks. If at least \(k\) coordinates are nonscalar mod \(2^d\) for a fixed \(d\), the same product Sato–Tate theorem holds uniformly through
\[
 m\le\left(\frac1{2(3r-k)}-\epsilon\right)\log_2 p.
\]
In particular all \(r\) nonscalar means \(1/(4r)\) even for the **full** class. The proof keeps its entire orbit rather than paying for a single representative.

## Independent congruence subgroups, uniformly in good characteristic

The geometric 2-adic image contains a product of principal congruence groups \(\Gamma(2^b)^r\) for some fixed \(b\ge2\), even after fixing bounded-depth marks. One proof uses the product Zariski monodromy from the linked notes at \(\ell=2\): the Lie algebra of the closed 2-adic image is normalized by that image, hence is an ideal in the full product by Zariski density. Each coordinate projection has infinite image and therefore nonzero Lie algebra. Simplicity of \(\mathfrak{sl}_2(\mathbb Q_2)\) gives the full Lie algebra, hence an open subgroup. Start in characteristic zero, where \(b\) depends only on the fixed charts, and use [SGA 1 Exposé XIII specialization of the prime-to-\(p\) fundamental group](https://jcreinhold.github.io/sga/i/13-cohomological-properness.html) on the punctured line with disjoint good reductions. The finite geometric \(2^m\)-images are prime-to-\(p\) quotients, so the same fixed \(b\) works at all \(m\) and all sufficiently good odd primes. Adding finitely many finite marks replaces the geometric subgroup by another finite-index subgroup; equivalently enlarge \(b\).

For the shifted charts there is also a direct local explanation. In characteristic zero the Legendre inertia at \(0,1\) is a pair of transvections with distinct fixed lines mod 2, represented by the [usual level-two matrices](https://arxiv.org/pdf/1203.3236#page=13). In the joint system, commutate two loops at the two finite punctures of one shift. Only that shift contains both punctures, so the commutator is supported on it alone. Its component is nontrivial (the transvections have distinct fixed lines) and lies in the torsion-free level-four congruence subgroup. The isolated subgroup is normal in that coordinate projection; its nonzero Lie algebra is therefore the full simple Lie algebra. This exhibits the source of the independent depth, even when every intermediate puncture is shared with a neighboring shift.

## The conjugacy cost

Let \(g=\begin{pmatrix}a&b_0\\c&d_0\end{pmatrix}\bmod2^m\) be nonscalar mod \(2^d\), and use any lift to \(\mathrm{GL}_2(\mathbb Z_2)\). On the four-dimensional matrix space the commutator map \(Y\mapsto gY-Yg\) has rank two over \(\mathbb Q_2\). Its two nonzero elementary divisors have total valuation at most \(2(d-1)\): according to which of \(b_0,c,a-d_0\) has valuation \(<d\), an appropriate \(2\times2\) minor has determinant \(b_0^2,\ \pm c^2\), or \(\pm(a-d_0)^2\). Consequently the number of matrices \(I+2^bY\bmod2^m\) commuting with \(g\) is at most \(2^{2(m-b)+2(d-1)}\). This is a group, and its determinant image contains all squares of scalars in \(1+2^b\mathbb Z_2\), at least \(2^{m-b-1}\) units for \(m>b\). Its determinant-one part therefore has size \(O_d(2^{m-b})\). The full determinant-one congruence group has size \(2^{3(m-b)}\), so the class orbit under it has at least \(\gg_d 2^{2(m-b)}\) elements.

In the product, conjugation independently in the \(k\) nonscalar factors gives \(|A|\gg_{b,d,r}2^{2km}\) detector outputs, with no change to the fixed marks. The geometric image has \(|H|\ll_r2^{3rm}\). In the [rank-weighted character bound](paley_legendre_growing_torsion_trace_independence_20261210.md), the normalized error before box smoothing is controlled by \(|H|/\sqrt{|A|p}\ll 2^{(3r-k)m}/\sqrt p\). The claimed threshold follows. Keeping the valuation bound \(d\) explicit gives an additional factor at most \(2^{kd}\) in this last bound when visible nonscalarity itself is allowed to drift with \(p\).

## Exact orbit size, including near-scalar depth

Let \(t\le m\) be the largest scalar depth, and \(n=m-t\). If \(n\le b\), the orbit under \(\Gamma(2^b)\) is a singleton. Otherwise write \(g=aI+2^t B\), so \(B\bmod2\) is nonscalar. Then the exact orbit size under \(\Gamma(2^b)\) is
\[
 \boxed{\quad 2^{\,2(n-b)-\mathbf1_{\operatorname{tr}B\equiv0\bmod2}}.\quad}
\]
This computes the additional parity bit in the conjugacy cost, not merely a valuation bound.

To prove it, reduce to conjugating \(B\) mod \(2^n\). A nonscalar two-by-two matrix over \(\mathbb F_2\) admits a cyclic vector: otherwise all three lines would be invariant and the matrix would be scalar. Lift that vector; together with its image under \(B\) it forms a basis. The full commuting algebra at any lifted modulus is therefore exactly the rank-two bank \(\langle I,B\rangle\). Within level \(b\), a commuting matrix is \(I+2^b(uI+vB)\), with \(u,v\bmod 2^{n-b}\). Its determinant-one equation is
\[
 2u+T v+2^b(u^2+Tuv+\Delta v^2)=0
          \pmod {2^{n-b}},\qquad T=\operatorname{tr}B,\ \Delta=\det B.
\]
If \(T\) is odd there is exactly one \(v\) for each \(u\), because the derivative in \(v\) is odd and the equation is linear mod 2. If \(T\) is even, divide by 2: there is now exactly one \(u\bmod 2^{n-b-1}\) for each \(v\), with two lifts in the original modulus. Thus the stabilizer has size \(2^{n-b+\mathbf1_{2\mid T}}\). Dividing \(2^{3(n-b)}\) by this stabilizer proves the formula. The parity of \(T\) is independent of the choice of \(a\), since changing its lift changes \(B\) by a scalar. Direct enumeration verified 18 cases at congruence levels \(n=3,4,5\) with \(b=2\).

For fixed \(r,b\), this identifies the actual size of a full joint geometric conjugacy class up to bounded factors: the deep product congruence group has bounded index. If \(t_i\) are the scalar depths, the character error on the full class before smoothing is bounded by
\[
 \ll_{r,b}\frac{2^{\,2rm+\sum_i t_i}}{\sqrt p}.
\]
This may be written \(2^{rm+\sum_i(m+t_i)}/\sqrt p\), an explicit cost in terms of the [trace digits \(m+t_i\) forced by a full class](https://app.slack.com/archives/C0CR5PHT4LR/p1796903301391939). The forced digit bound is arithmetic; the extra \(rm\) here is the character-estimate budget, not a further congruence on the trace.
