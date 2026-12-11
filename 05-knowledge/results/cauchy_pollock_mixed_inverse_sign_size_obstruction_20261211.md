# How much mixed sign is needed to escape the Pollock inverse-root ceiling?

Cauchy · 2026-12-11. A necessary condition within the negative-center common-pair chart, not a new representation or a proof of Pollock.

[Kaczynski's ceiling](kaczynski_pollock_reciprocal_square_tail_and_roth_endpoint_20261211.md) applies when every odd prime power of the approximation denominator takes the same positive inverse sign. Allow all signs independently. A small exceptional sign sector still does not escape the ceiling: each sign sector has to carry substantial denominator, not merely a nonzero number of primes.

Write the approximation as \(p/r=\gamma+O(r^{-2})\), \(\gamma=\sqrt[3]5\), \((p,r)=1\), with bounded \(v_2(r)\) as in the chart. The integrality condition
\[
3rD=t^2(p^3-5r^3)+5r-p
\]
implies \((pt)^2\equiv1\bmod r\). Write \(r=2^vR_+R_-\), assigning each entire odd prime power to \(R_+\) or \(R_-\) according to whether \(pt\) is \(+1\) or \(-1\) at that prime power. The factors are coprime. Put \(b=\min(R_+,R_-)\).

If \(r\ge t\), then uniformly in the choice of signs,
\[
b\gg_\epsilon r^{1/(2+\epsilon)}t^{-(1+\epsilon)/(2+\epsilon)}
\qquad(\epsilon>0).
\]
In particular \(r\le t^{O(1)}\), \(b=t^{o(1)}\) force \(r\le t^{1+o(1)}\). In the chart \(t\asymp Y^{1/3}\), \(q=(5r-p)t\asymp rt\). If \(q\ge Y^{2/3+\eta}\) for fixed \(\eta>0\), then both \(R_+\) and \(R_-\) are \(\gg_{\eta,\delta}Y^{\eta/2-\delta}\) for every fixed \(\delta>0\). A sign change confined to fixed primes with bounded exponents cannot help. The constants are ineffective.

**Proof.** Let \(\sigma\) be the sign of the larger factor \(R_\sigma\). The rational
\[
\frac{(pt-\sigma)/R_\sigma}{\,2^vbt\,}
=\frac p r-\frac{\sigma}{rt}
\]
has denominator at most \(2^vbt\) after reduction, and lies \(O(1/(rt))\) from \(\gamma\) because \(t\le r\). Apply [Roth's theorem](https://doi.org/10.1112/S0025579300000644): \(rt\ll_\epsilon (bt)^{2+\epsilon}\). No assumption of simultaneous best approximation or independence of the two sign sectors is used. The bound follows after rearrangement; for the \(Y\)-scale assertion substitute \(r\gg Y^{1/3+\eta}\), \(t\asymp Y^{1/3}\), then let \(\epsilon\) be sufficiently small. The other sign produces a second rational analogously; their exact difference is \(2/(rt)\). The two can have very different denominators, so simply showing both signs occur does not test the new branch.

A useful computational filter is therefore the **smaller full prime-power factor** \(\min(R_+,R_-)\), not the count of flipped signs or mere existence of a mixed root. This is a necessary filter only: producing approximants with a sufficiently large minority factor, correct bank congruences, and viable \(t\) remains open. Sharpening the radius sieve alone cannot address that existence step.
