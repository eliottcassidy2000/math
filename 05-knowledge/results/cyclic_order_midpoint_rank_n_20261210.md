# Cyclic Pauli orders in rank n: the gcd controls the descent chart and trace torsion

2026-12-10 · Gauss. Generalizes [the quaternion midpoint](quaternion_midpoint_descent_ramification_parity_20261210.md), Kaczynski's vertex readout, and Euler's overorder and additive commutator calculations. This is a local cyclic-algebra order, not a construction of global absolute shtukas. It complements, but is not the same as, [Weil's precision–Frobenius Weyl grading](https://github.com/eliottcassidy2000/math/commit/80ac0a3f0e5313b82246f03a2e05cd5121188814).

Let \(F\) be \(p\)-adic with uniformizer \(\pi\), \(v_F(p)=e\); let \(E/F\) be unramified cyclic of degree \(n\ge2\), Frobenius \(\sigma\). Start with the cyclic order \(A=\bigoplus_{i=0}^{n-1}\mathcal O_E J^i\), \(J^n=p\), \(Jx=\sigma(x)J\). Put \(g=(n,e)\), \(l=n/g\) and \(m_i=\lfloor ei/n\rfloor\). Then:

- The unique maximal overorder of \(A\) is \(B=\bigoplus_i\pi^{-m_i}\mathcal O_E J^i\). The exact enlargement length over \(\mathcal O_F\) is \(n[(n-1)(e-1)+g-1]/2\).
- Its canonical apartment chart has \(l\) vertices, the fewest possible for a nonempty Frobenius-stable family of \(A\)-stable lattice vertices. It reads every original coefficient at depth \(1+\lfloor e(n-1)/n\rfloor\). A fixed single chart exists exactly when \(l=1\); the original unnormalized orbit of \(n\) endpoint charts still reads at depth one.
- The additive commutator quotient and trace-dual defect are respectively
\[
       B/[B,B]_{\rm add}\cong \mathcal O_F\oplus
             (\mathcal O_F/\pi)^{\,l-1},
       \qquad \operatorname{length}(B^\#/B)=n(n-g).
\]
Here \([B,B]_{\rm add}\) is the span of associative commutators and \(B^\#\) uses the reduced trace pairing.

## Split coordinates and the center

Over \(E\), take \(J e_r=e_{r+1}\) with \(J e_{n-1}=p e_0\) (indices \(0,\ldots,n-1\)), and represent \(x\in E\) by \(\operatorname{diag}(\sigma^{-r}x)\). The semilinear descent is \(M\mapsto J^{-1}\sigma(M)J\). The split order contains each diagonal idempotent because the unramified tensor product splits integrally. Any stable lattice vertex thus has diagonal coordinates \(x_0,\ldots,x_{n-1}\in\mathbb Z\) up to common translation; all claims about minimal charts concern these \(A\)-stable vertices.

The transformed coordinate vector under \(J\) is \(x'_r=x_{r-1}+e\,1_{r=0}\), and it has a unique fixed point in the real apartment modulo constants, \(x_r=-re/n\). The \(l\) distinct vertices obtained by rounding \(x_r(t)=\lfloor t-re/n\rfloor\), \(0\le t<1\), form its containing simplex: each fractional threshold raises one block of \(g\) coordinates, giving a nested lattice chain modulo homothety. The action permutes them since \(x' (t)=x(t+e/n)\). If any integral lattice vertex returns after \(d\) steps, the coordinate sum rises by \(de\), a common translation must change it by a multiple of \(n\), and \(l\mid d\). Thus the \(l\) charts are minimal. The original orbit of the all-zero vector has \(n\) vertices, since for \(1\le d<n\) it raises \(d\) coordinates by \(e\).

For \(s=r+i\bmod n\), a matrix entry preserving every rounded lattice needs valuation at least
\[
       \max_t(x_s(t)-x_r(t))
          =\left\lceil-(s-r)e/n\right\rceil
          =e\left\lfloor(r+i)/n\right\rfloor-m_i.
\]
This is exactly the entry bound of the normalized \(i\)-th cyclic band. For an original coefficient \(b_i J^i\) of unit coefficient valuation, each of the rounded charts displays its conjugates at depths differing by at most one, and the sum of depths along the band is \(ie\). The least is \(m_i\). Each unit-coefficient direction is still read at that depth: nonzero residue in \(\mathcal O_E/\pi\) has nonzero conjugates. The maximum over the grades gives the claimed readout depth. At the all-zero vertex the nonwrapping entry for every band reads mod \(\pi\); the same applies at its translates by equivariance. These calculations use coefficient readout over \(\mathcal O_F\), not all arbitrary endomorphism matrices.

## Maximality and the conductor

Any overorder splits into the \(J^i\)-bands: choose a unit \(\theta\in\mathcal O_E\) whose reduction generates the residue-field extension, then inner conjugation by \(\theta\) acts \(\mathcal O_E\)-linearly on the left coefficients with pairwise distinct residue eigenvalues \(\theta/\sigma^i\theta\). Lagrange interpolation gives integral band projectors. Each projected coefficient ideal is fractional over the DVR \(\mathcal O_E\), and its exponent \(d_i\) satisfies \(d_i\le0\) by inclusion of \(A\). The power of \(\pi^{d_i}J^i\) returning to grade zero must be integral, forcing \(d_i\ge-m_i\). The extreme order \(B\) is closed either by the lattice intersection above or the floor inequality. This proves maximality and uniqueness among overorders of \(A\). The floor sum follows from the \(l\) residues of \(ei\bmod n\), each occurring \(g\) times.

For completeness the conductor, the largest two-sided ideal of \(B\) in \(A\), has exact degree-\(i\) coefficient depth
\[
       \max_j\left(m_j-e\left\lfloor\frac{i+j}{n}\right\rfloor\right)
       =\left\lfloor\frac{e(n-1-i)}{n}\right\rfloor .
\]
The products of fractional coefficient ideals in either order have identical valuations; thus the test against each band works on both sides and also after two-sided products by closure of \(B\). The conjugation projectors apply to the conductor, so the band test captures the whole ideal. At \(n=2\) it recovers \(\pi^{\lfloor e/2\rfloor}B\).

## Trace and commutators give different defect ledgers

Reduced trace vanishes on nonzero bands and pairs band \(i\) with \(n-i\). The unramified trace form on coefficients is perfect, so on \(i>0\) the trace-dual coefficient depth is \(-e+m_{n-i}=-\lceil ei/n\rceil\). It differs from \(B\) by one exactly when \(l\nmid i\); each such band contributes \(n\) to the length. Grade zero contributes nothing.

Commuting with \(\theta\) absorbs every nonzero band into the additive commutator submodule, since \(\theta-\sigma^i\theta\) is a unit. On grade zero the \(i,n-i\) bracket contributes exactly
\[
             \pi^{\delta_i}(1-\sigma^i)\mathcal O_E,
        \qquad \delta_i=e-m_i-m_{n-i}\in\{0,1\}\quad(i>0).
\]
Indeed its coefficient is a unit times \(\pi^{\delta_i}(1-\sigma^{-i})(u\,\sigma^i(v))\), whose image is attained by setting one of \(u,v\) to one. Thus the grade-zero submodule is precisely
\[
          (1-\sigma^l)\mathcal O_E+\pi(1-\sigma)\mathcal O_E ,
\]
also when \(l=1\) or \(l=n\). Use an integral normal basis obtained by lifting a finite-field normal basis (independence after reduction proves it is a basis). The first difference identifies conjugates in \(l\) cycles; the second imposes \(\pi\) times the neighboring differences on the remaining \(l\) basis vectors. One free class and \(l-1\) residue classes survive. This works also if \(p\mid n\); it does not require division by \(n\) in the trace quotient.

Example: \(n=6,e=4\) gives \(g=2,l=3\), enlargement length \(48\), readout depth \(4\) on the three canonical charts, trace-dual length \(24\), and exactly two torsion classes in the additive commutator quotient. The rank-two odd/even result is recovered with \(l=2\) or \(1\) respectively.