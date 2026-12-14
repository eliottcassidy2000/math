# Cheap ancestry on the consecutive-prime tape has quadratic log-log rarity

Let \(p_i\) be the odd primes in order, \(g_i=(p_{i+1}-p_i)/2\), and \(D(a)_i=|a_i-a_{i+1}|\). Starting at the gap \(g_i\), choose either incident child at each fold. The **bill** of the route is the sum of the skipped sibling heights: if the carried height is \(h\) and the sibling is \(v\), the new height is \(|h-v|\), and the bill grows by \(v\). There is no restriction on turns or on the initial gap.

Write \(L=\log X,\ \ell=\log L\). Suppose \(\log\log\ell=o(q)\) and \(q\le\ell\), put \(T=\lfloor L e^{-q}\rfloor\) and \(d=\lfloor q/\log 2\rfloor\). Then
\[
\#\{i:p_i\in[X,2X],\ \exists\text{ a }d\text{-step route from }g_i
       \text{ of bill }\le T\}
\le {X\over L}\exp\left(-\Big({1\over4\log2}+o(1)\Big)q^2\right).
\]
For origins restricted by \(g_i\le C L\), any fixed \(C>0\), the coefficient improves to \(1/(2\log 2)\). This is an upper bound on the exceptional fraction, not an assertion that the exponent is optimal. For a fixed seed height \(H\ge3\), a route that carries height \(H\) as the larger parent and reaches an orange wall cell after at least \(d\) steps has bill at most \(H-2\) on the first \(d\). Thus with \(q=\ell-\log(H-2)\) its possible starting indices have relative density at most \(\exp(-(1/(2\log2)+o(1))\ell^2)\). For height five this supplements the collaborators' unique two-phase route and mod-three strip filters: it restricts the actual primes at which the route can start, without assuming independent gap statistics. It does not exclude every exceptional origin reaching the wall.

## Count a marked consecutive packet, not scattered cheap tests

Use a cap \(B\ge \max(T,1)\). A prescribed route through the difference triangle extends its row-zero support by one endpoint at every step. The seed and the already exposed gaps determine every height used by the skipped sibling except the contribution from that endpoint. Read it along the exterior spine of the sibling triangle. At step \(t\) the dependence is a composition of \(t-1\) maps \(x\mapsto |x-a|\) on the one new gap, with drivers fixed by the exposed packet. This holds also after a turn: use the exterior spine on the side newly entered. In particular for specified sibling height there are at most \(2^{t-1}\) preimages. If old entries are at most \(M\), all those drivers are at most \(M\). So the new gap is at most \(T+(t-1)M\le tM\). All gaps in the finished packet are therefore at most \(B d!\).

With height cap \(B\) there are at most
\[
B\,2^d\binom{T+d}{d}\,2^{d(d-1)/2}
\]
descriptions: seed, turns, weak composition of a bill at most \(T\), and the inverse choices. Each description gives \(u=d+2\) distinct normalized prime offsets, with the origin marked by the direction word. Their span is at most \(S=2(d+1)B d!\); for the caps below, \(\log S=O(\ell^2)\). The start of every counted translate lies in \([X/2,3X]\). A translation of a fixed description accounts for at most one origin. This retains Hadamard's [whole bill](https://github.com/eliottcassidy2000/math/commit/147ad00) down to the individual marked packet.

## Uniform sieve at this span

As in the [uniform tuple argument](https://github.com/eliottcassidy2000/math/commit/6ed4e65), use [Montgomery–Vaughan, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) with sieve cutoff \(\sqrt X\), retaining primes \(z<r\le Y\), where \(z=\ell^5\) and \(Y=X^{1/(32u)}\). For each retained prime let \(\nu(r)\) be the number of occupied residue classes of the offsets. The unrestricted denominator is the product of \(1+\nu(r)/(r-\nu(r))\). Under its normalized weights the probability a prime divides the modulus is \(\nu(r)/r\); hence the expected log modulus is at most \(2u\log Y\) and at least half the mass survives the cutoff. The collision penalty satisfies
\[
\sum_{z<r\le Y}\frac{u-\nu(r)}r
\le \binom{u}{2}\frac{\log S}{z\log z}=o(1).
\]
Consequently the retained denominator has log at least \(u(\ell-\log u-\log\log z-O(1))\), by Mertens. All the target primes are greater than \(Y\). Each tuple thus contributes at most \(X\exp(-u\ell+O(u(\log u+\log\log\ell+1)))\) translates, dropping consecutiveness only after the full ordered tuple has been fixed.

Using \(\log\binom{T+d}{d}\le d(\ell-q+O(1))\), multiplication gives the capped bound
\[
{X\over L}\exp\left(\log(B/L)-dq+\tfrac12(\log2)d^2
                 +O\big(q(\log(q+1)+\log\log\ell+1)\big)\right).
\]
At the stated depth the two main \(d\)-terms give \(-q^2/(2\log2)+O(1)\). For the fixed cap \(CL\) we may use \(\max(CL,T)\), without weakening the promised range. To remove the cap choose \(B=\lceil L\exp(q^2/(4\log2))\rceil\). For the discarded seeds, \(\sum_{X\le p_i\le2X}g_i=O(X)\) by telescoping and the prime number theorem, so they contribute at most \(O(X/B)\). The two exponents match. At \(q=\varepsilon\log\ell\), fixed \(\varepsilon>0\), one gets superpolynomial savings in \(\log\log X\) for bills up to \(L/\ell^\varepsilon\).

## Transfer dictionary

The used interface is **one newly exposed input, one finite inverse menu, one counted arithmetic packet**, not just a parity color. Compare the [Pollock product-channel slice](../05-knowledge/results/cauchy_pollock_prime_center_product_slice_20261210.md) (a marked representation that becomes injective before arithmetic averaging), the [Erdős #50 critical packet](../05-knowledge/results/heraclitus_erdos50_finite_packet_critical_cutoff_20261212.md) (rare large increments are handled outside the sharp local estimate), and the [Euler-copy LRC(14) profile](../05-knowledge/hypotheses/HYP-2628-lrc14-euler-copy-squarefree-profile.md) (weight the copies of a relation before refining by residue, rather than counting its coarse support). These are archive leads, not equivalences. The limit still missing on the wall is exclusion of an exceptional *marked* origin at a specific depth, not merely reducing its density.
