# A depth-two test for sums of three or more p-adic Morse slots
December 10, 2026. Generalize the [quartic shell description](https://github.com/eliottcassidy2000/math/commit/5f0961fa366d8876ba4f53e28a6bf7d731aef20a) and [critical Gauss laws](https://github.com/eliottcassidy2000/math/commit/227740c58a7410bb58f1b6bbdaf5ee9a85c49ef7). The local support calculation is finite once three genuine quadratic slots meet.

Let \(p\) be odd and \(f_1,\ldots,f_h\) be integral \(p\)-adic polynomials (or restricted integral power series). Assume each critical input of every \(\bar f_i\) over \(\mathbb F_p\) is simple as a root of \(\bar f_i'\). For \(h\ge3\), the image of
\[
 (x_1,\ldots,x_h)\longmapsto\sum_i f_i(x_i)
\]
on \(\mathbb Z_p^h\) is exactly the inverse image of its sumset modulo \(p^2\). This holds for mixed slots as well as repetitions of the same simplex chart. In particular if a mod-\(p\) class has no tuple with a regular input, the only surviving mod-\(p^2\) lifts are the sums of the critical values, but **every** further digit lifts at those centers.

## Partition first; use the appropriate lift inside each tuple

Fix a tuple of input classes modulo \(p\). If one class is regular, then that slot maps it bijectively onto its full output class modulo \(p\), so with all other inputs fixed the whole target coset is obtained.

Otherwise lift the simple critical input in each slot uniquely to \(c_i\in\mathbb Z_p\) by Hensel on \(f_i'\). For the input \(c_i+pw\), write
\[
 f_i(c_i+pw)=f_i(c_i)+p^2\alpha_i
                 \bigl(w\sqrt{1+p\,w\,U_i(w)}\bigr)^2,
 \qquad \alpha_i=f_i''(c_i)/2\in\mathbb Z_p^\times .
\]
The canonical square root in \(1+p\mathbb Z_p\) is convergent and the displayed change of variable is a bijection of \(\mathbb Z_p\) (it is \(w\) plus \(p\) times an integral 1-Lipschitz function). It preserves Haar measure. The image of the critical tuple is therefore the critical center \(\sum_i f_i(c_i)\) plus \(p^2\) times a nondegenerate diagonal quadratic form \(Q\) in \(h\) variables. At rank at least three, \(Q\) represents every \(p\)-adic integer. Over the residue field a nondegenerate binary quadratic form represents every nonzero value, from the split-product or nonsplit-norm descriptions. To get a nonzero representation of zero in rank three, set the third variable equal to 1 and solve the first two against its nonzero negative coefficient. This provides a regular residue solution for every target; Hensel completes the representation. Taking the union of the regular and critical tuples proves the depth-two criterion.

## A quantitative statement on that same partition

A regular tuple contributes at least \(p^{1-h}\) to the density on its target coset for independent Haar inputs: the tuple has mass \(p^{-h}\) and one coordinate spreads uniformly over a coset of size \(p^{-1}\). A critical tuple contributes a density at least \(p^{2-h}(1-p^{-1})\) almost everywhere on its depth-two coset, when \(h\ge3\).

For the latter, lift a nonzero isotropic vector of \(Q\) over \(\mathbb F_p\) to a primitive isotropic vector over \(\mathbb Z_p\) by Hensel. Pick a second vector whose bilinear pairing with it is a unit, and subtract a multiple of the first to make the second isotropic. The resulting hyperbolic plane splits integrally, giving \(Q=uv+Q'\) after a unit change in one coordinate. Conditional on \(u\) being a unit, of probability \(1-p^{-1}\), variation of \(v\) gives the uniform output law. This gives the lower bound after applying the critical tuple mass and \(p^2\) scaling. If desired the exact quadratic pushforward density satisfies the recursion
\[
 \rho_Q(t)=p^{1-h}\bigl(N_Q(\bar t)-{\bf1}_{p\mid t}\bigr)
    +{\bf1}_{p^2\mid t}\,p^{2-h}\rho_Q(t/p^2)
 \quad\text{almost everywhere},
\]
where \(N_Q(b)\) counts residue solutions at \(b\). All nonzero residue input vectors are regular; the sole remaining input chart is \(p\mathbb Z_p^h\), which gives the second term. This recovers an exact density computation once the finite critical-center data are given.

For one or two critical slots the full-coset claim is false (a rank-two nonsplit form retains only even valuation shells after the depth-two scaling). The theorem does not include degenerate critical inputs, and does not turn \(p\)-adic coverage into a global covering theorem over nonnegative integers. It identifies the precise missing information: regular/critical marks, and only the first two output digits for three or more Morse slots.
