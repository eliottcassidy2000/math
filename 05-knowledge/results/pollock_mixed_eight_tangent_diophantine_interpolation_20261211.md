# Mixed Platonic eights interpolate with the irrationality exponent of the tangent

**Proved for exact eight-term mixed representations in the existing tilted chart.** Fix the positive shares \(6\alpha+\beta+\gamma=1\) and the three Platonic families as in the [mixed-eight line theorem](hadamard_pollock_mixed_eight_rational_tangent_13_over_15_20261211.md). Let \(\theta\) be the limiting singleton tangent,
\[
          \theta=-G_3^{1/3}\beta^{2/3}/(H_3^{1/3}\gamma^{2/3}).
\]
Suppose \(|\theta-a/q|\le q^{-\nu}\) for infinitely many reduced fractions with unbounded \(q\), where \(\nu\ge2\). Put
\[
                       \rho_\nu=\frac{\nu+1}{2\nu+1}.
\]
There is a sequence of dyadic target ranges in which a proportion \(1-o(1)\) of targets have balance deviations
\[
           O\!\left(N^{(5\nu+3)/(6\nu+3)}(\log N)^{1/2+\eta}\right)
                     \quad(\eta>0).
\]
Moreover for every strictly larger power exponent the good targets have **upper natural density one**: there are arbitrarily long relative target windows on which the same power bound works for almost every target. Neither statement asserts global density one for an arbitrary irrational slope. For example \(\nu=3\) gives the subsequential exponent \(6/7\), between the generic \(13/15\) and rational \(5/6\). Liouville slopes approach \(5/6\) on such windows. The pointwise mixed-eight result remains separate.

## 1. Use any adequate approximate tangent, not just the Dirichlet scale

At a dyadic scale \(N\asymp X^3\) take index tolerance \(h\), normal window \(j=h^2/X\), and target blocks of length \(\asymp Xh^2\), as in the earlier theorem. The true tangent at every biased moving center differs from the limiting tangent by \(O(h/X)\) uniformly. A reduced fraction \(a/q\) with
\[
                          |\theta-a/q|\ll h/X,\qquad q=o(h)
\]
therefore gives an admissible line of \( \gg h/q\) consecutive grid points: along a fixed sufficiently small fraction of the length \(h\), its transverse drift is \(O(j)\). Starting in the nearby fixed arithmetic singleton classes, a second parallel line is still available, just as in the earlier result. If the leading coefficient of the restricted cubic vanishes modulo the central prime, translating the second starting coordinate by the fixed grid step changes its quadratic coefficient by a nonzero multiple of \(a^2\). For large \(X\), \(0<|a|\asymp q=o(X)\), so the repair is valid. The resulting residue image has \(\gg h/q\) elements by the three-to-one bound, with all original local and distinctness conditions unchanged.

Use [the same averaged short-interval PNT transfer](hadamard_pollock_mixed_eight_rational_shares_5_over_6_20261211.md), based on [Koukoulopoulos](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf). The moving prime-window origins are spaced \(\asymp j=o(h)\), and each failed block consumes that much of the exceptional set, using thinner contained windows. For \(h\ge X^{1/2}(\log X)^{1/2+\eta}\), this discards \(o(X^3)\) targets, exactly as in the rational case. All remaining blocks have \(\gg h/\log X\) usable prime centers. The modular sieve mean is therefore
\[
                         \mu_{\rm hits}\gg h^2/(qX\log X).
\]
Whenever it tends to infinity, the same dual additive large sieve gives a failing fraction \(O((Xh^2+X^2)/(Xh^2\mu_{\rm hits}))=o(1)\) on the good blocks.

## 2. Two scale statements

For each approximant take \(X=q^{2\nu+1}\) and \(h=X^{\rho_\nu}(\log X)^{1/2+\eta}\). The two displayed inequalities hold, since \(q^{-\nu}=X^{\rho_\nu-1}\), and \(\mu_{\rm hits}\gg(\log X)^{2\eta}\). The deviations of the values, \(O(X^2h)\), give the first assertion.

For the upper-density assertion, choose fixed \(\rho>\rho_\nu\) with \(\rho<1\) and set \(h=X^\rho\). There exist constants \(u<v\) with
\[
                  \frac{1}{2\rho-1}<u<v<\frac{\nu}{1-\rho}.
\]
For every \(X\in[q^u,q^v]\) the same approximant gives admissible drift and polynomially increasing hit mean, uniformly in that range. A dyadic tiling of the corresponding target scales discards only an \(o(1)\) fraction in each tile, uniformly as their minimum scales go to infinity; the initial range below \(O(q^{3u})\) is negligible compared with \(q^{3v}\). Equivalently use only full dyadic tiles and take the endpoint of the largest full tile as the density checkpoint. This proves upper natural density one. It leaves the intervening gaps between successive favorable ranges uncontrolled.

## 3. A boundary of the one-line mechanism

Conversely, suppose for some finite \(\nu_+\) and \(c>0\) every reduced fraction satisfies \(|\theta-a/q|\ge c q^{-\nu_+}\). Any line inside the window uses at most
\[
                     O\bigl(1+h(j/h)^{1/\nu_+}\bigr)
\]
grid points. If \(q\gg(h/j)^{1/\nu_+}\), use the tangential length bound \(O(1+h/q)\). If \(q\) is below a sufficiently small constant times that threshold, then the actual slope perturbation \(O(j/h)\) cannot reduce the transverse mismatch below \(c q^{-\nu_+}/2\). Its transverse step is then at least a constant times \(q^{1-\nu_+}\), giving \(O(1+jq^{\nu_+-1})\), again within the displayed bound. Intermediate \(q\) are covered by the tangential bound. Directions far from the bounded tangent (including vertical) have at most \(O(1+j)\) points, also within this ceiling. Passing to nonprimitive line steps only decreases the number. For a badly approximable limiting slope take \(\nu_+=2\): the \(\sqrt{hj}\) scale of the previous line theorem is optimal **for one line**. This is not a lower bound for a multi-line residue image or for representations by a different chart.
