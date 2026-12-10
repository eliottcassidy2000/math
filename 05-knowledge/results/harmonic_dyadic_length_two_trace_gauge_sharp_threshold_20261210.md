# A sharp mixed-dyadic trace gauge for value-and-derivative charts

December 10, 2026. [Euler's equal-characteristic-two gauge criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796878748760459) makes even jets repairable there. In mixed characteristic the ordinary diagonal can survive after multiplication by 2 has already died. For length-two jets on an equidistant cluster, a single explicit polynomial gauge removes it, with no additional ramification cost.

Let \(O\) be a mixed-characteristic DVR of residue characteristic 2, \(e=v(2)\), and let \(s\ge2\) nodes \(a_i=\pi^w u_i\) have every pairwise gap of valuation \(w>0\). Translation allows this form; the \(u_i\) lie in \(O\), with distinct residues. Give every node length two. Write \(P(X)=\prod_i(X-a_i)^2\), and use the [conductor residue pairing](https://github.com/eliottcassidy2000/math/commit/5b9209f160781c89a411a73a4fdd1588b968c6cb) on the finite conductor quotient.

**Theorem.** A polynomial gauge that is a unit on each local chart and makes the residue pairing alternating exists **if and only if**
\[
 e\ge 2(s-1)w .
\]
This is exactly the condition that 2 annihilates the conductor quotient. A gauge can be chosen of degree at most \(2s-3\), with constant term 1 after translation.

## Local obstruction and the diagonal to cancel

Put \(D_i=\prod_{j\ne i}(a_i-a_j)\), \(S_i=\sum_{j\ne i}(a_i-a_j)^{-1}\). The local conductor generator in coordinates \(Y=X-a_i\), modulo \(Y^2\), is \(D_i^2(1+2S_iY)\). Alternation of a symmetric perfect pairing implies \(2M=0\) on its module \(M\), by polarization and perfection. Taking the constant term in the conductor generator shows this requires \(e\ge v(D_i^2)=2(s-1)w\). Conversely at that threshold
\[
 2D_i^{-2}\in O,\qquad 4S_iD_i^{-2}\in O
\]
since \(v(S_i)\ge-w\), so 2 annihilates every local conductor quotient. These estimates use the actual conductor, not just reduction of the target module.

For a gauge \(g\), the remaining local self-pairing of 1 is the coefficient
\[
 (g'(a_i)-2 S_i g(a_i))/D_i^2\pmod O.
\]
Once this vanishes at each node, all diagonals vanish: a local section is \(h_0+h_1Y\) and its square modulo \(Y^2\) is \(h_0^2+2h_0h_1Y\); the second part pairs trivially since 2 kills the quotient. As an example, in the standard two-node chart with an uncorrected trace the displayed diagonal has valuation \(e-3w\), so the uncorrected choice remains nonalternating for \(2w\le e<3w\).

## One missing interpolation coefficient vanishes for all positions

Let \(\sigma_i=\pi^wS_i\), and interpolate the values \(\sigma_i\) at the \(s\) distinct unit-separated addresses \(u_i^2\). There is an integral interpolation polynomial of degree \(<s\). Its top coefficient is
\[
 C=\sum_i\frac{\sigma_i}{\prod_{j\ne i}(u_i^2-u_j^2)}.
\]
Modulo \(2O\) this coefficient is zero. Indeed, the denominators become \(\prod_{j\ne i}(u_i-u_j)^2\) and the universal identity
\[
 \sum_i\frac{\sum_{j\ne i}(u_i-u_j)^{-1}}{\prod_{j\ne i}(u_i-u_j)^2}=0
\]
holds integrally whenever differences are units. To prove it, first take distinct indeterminates over \(\mathbb Q\): the residues of \(1/\prod_i(X-u_i)^2\) are minus twice the summands, and they sum to zero by the residue at infinity. Divide by \(-2\) over the universal rational function field. Clearing only products of differences gives an integral polynomial identity, so it reduces over \(O/(2)\) as well. Removing the top term leaves \(K(Z)=\sum_{j=0}^{s-2}c_j Z^j\) with \(K(u_i^2)\equiv\sigma_i\bmod 2O\).

## Explicit lift

Use
\[
 g(X)=1+\sum_{j=0}^{s-2}
   \frac{2\,c_j}{(2j+1)\pi^{(2j+1)w}}X^{2j+1}.
\]
It is integral: \(2j+1\) is a unit and \(e\ge2(s-1)w>(2s-3)w\). At each node \(g(a_i)\equiv1\bmod 2O\), so it is a unit there, and \(g'(a_i)=2K(u_i^2)/\pi^w\). Hence the diagonal numerator has valuation at least \(2e-w\), which is at least \(2(s-1)w\), and the displayed diagonal vanishes. Since \(g\) is a polynomial and acts invertibly on the conductor quotient, it preserves the polynomial chart's self-annihilator while changing its trace. This is a repair of the pairing, not a claim that the underlying conductor extension splits.

Thus for these equal length-two charts the last missing diagonal is not a new inverse-matrix digit. It is canceled globally by the vanishing leading coefficient of one address interpolation problem.
