# A primorial-scale cycle extension in the gaps of a prime-degree plateau

December 10, 2026. This fills the growing-residue case left by [the zero/one mark jump](tournament_weighted_frobenius_purity_and_one_mark_cycle_jump_20261210.md). Fix \(q\), a descended line with at most ten geometric exclusions, and the interior plateau
\[
(1+\epsilon)q^{D-2}\le r\le (1-\epsilon)q^D
\]
with \(D\) an odd prime tending to infinity. As before choose (support, invariant tournament) uniformly, so supports are weighted by the number of orientations. Write \(\rho=r\bmod D\) with \(0\le \rho<D\). If \(\rho\to\infty\), then with probability \(1-2^{-\Omega_{q,\epsilon}(r/D)}\), the tournament is strong and its least extension \(E_{\rm cyc}\) admitting a fixed directed Hamilton cycle satisfies
\[
 \boxed{\quad \log E_{\rm cyc}=\log D+(1+o(1))\log_q\rho.\quad}
\]
In particular for \(\rho\asymp D\), the least cycle extension is \(D^{1+1/\log q+o(1)}\), with natural logarithm in the exponent. This is neither the base-field purity at \(\rho=0\) nor the single-prime cost \(D\) when a few rational marks alone can complete the residue.

## The exact integer cost that drives the typical profile

Use the [plateau localization](tournament_frobenius_degree_entropy_sawtooth_and_spillover_20261210.md): outside an exponentially negligible set, every profile has all but \(O_{q,\epsilon}(D)\) vertices in degree \(D\). The negligible bound follows from the sharp one-sided plateau penalty \(\bigl(\tfrac23-O(1/D)\bigr)rw/D\) for nondivisor mass \(w\), compared with a residue-completed benchmark and the \(2^{O_q(r)}\) total support factor: take the constant in the \(O(D)\) cutoff sufficiently large. The same estimates first exclude other dominant degrees at scale \(r^2/D^2\); proper divisors of the prime \(D\) are just the bounded rational supply. Reuse also the strong-flow bound for the tournament-weighted ensemble.

If the numbers of minority closed points in degree \(d\ne D\) are \(n_d\), put
\[
 C=\sum_{d\ne D} n_d\bigl(d-\gcd(D,d)\bigr).
\]
Writing \(W=\sum_{d\ne D}dn_d=O(D)\), the exact comparison exponent is
\[
 B=\frac{r(r-1)}{2D}-\frac{r}{D}C+O(D^2).
\]
Indeed the pair law weights a geometric pair of degrees \(d,e\) by \(1/\operatorname{lcm}(d,e)\); relative to \(1/D\), the mixed comparison loss is \((r-W)C/D\), and all minority-minority comparisons cost at most \(O(W^2)\) in either direction. The orbit-count subtraction differs from \(r/(2D)\) by \(O(W)\).

One unit of \(C\) outweighs all other terms when comparing profiles in this range. Cancel the \(\binom{I(D)}{m}\) count of dominant slots against any minimizing benchmark: \(m=(r-W)/D\) changes by \(O(1)\) and occupancy stays in a fixed interior interval, so the ratio is bounded. Minority choices across \(W=O(D)\) cost only \(\exp(O_q(D))\). Hence all nonminimizers combined have probability \(2^{-\Omega(r/D)}\). Minimize \(C\) among the localized profiles.

A costly minority point of degree a proper multiple of \(D\) cannot occur in a minimizer: replace it by the same geometric mass from unused degree-\(D\) slots. For the remaining minority let \(h\le I(1)\) be its rational count, \(w\) its nonrational mass, and \(k\) its nonrational closed-point count. Then \(C=w-k\ge 2w/3\), and \(w+h\equiv\rho\bmod D\). There is a benchmark with \(w=\rho,h=0\) and cost at most \(\rho\): use one available odd degree if \(\rho\) is odd, and otherwise a fixed available odd degree and the large odd remaining degree. This is possible for all sufficiently large \(\rho\) by the supply of closed points. Thus a wrapped choice \(w\ge \rho+D-h\) costs more than the benchmark for large \(D\), since \(\rho<D\) and \(h\) is bounded. Consequently **every minimizer has \(w=\rho-h\)**, and, for its selected \(h\), it has the maximum possible \(k\) among nonrational closed points of total degree \(w\).

## Maximizing the number of points forces a nearly full small-degree range

List the available odd nonrational closed points with multiplicity by degree, writing \(e_1\le e_2\le\cdots\) for their degrees and \(S_k=\sum_{i\le k}e_i\). For convenience the list can include degrees \(\ge D\); the construction below never needs them. The usual count \(I(d)=q^d/d+O(q^{d/2})\) gives
\[
 e_k=(1+o(1))\log_q k,\qquad S_k=(1+o(1))k\log_q k.
\]
For large \(w\), take the largest \(k\equiv w\bmod2\) with \(S_k\le w\). If \(R=w-S_k>0\), it is even and smaller than \(e_{k+1}+e_{k+2}\); replace the last point with one in degree \(e_k+R\), which is available, is not already used, and is \(O(\log w)\ll D\). Thus this \(k\) is the true maximum. Set \(t=\log_q\rho\). We have \(k=(1+o(1))w/\log_q w\), so \(e_k,e_{k+2}=(1+o(1))t\) and \(R=O(t)\).

For any minimizing profile with this \(h\), sort its actual nonrational degrees \(a_1,\ldots,a_k\). Coordinatewise \(a_i\ge e_i\) and \(\sum(a_i-e_i)=R\).

* Fix \(\delta>0\). Every missing point among the first \(k\) of degree \(\le(1-\delta)t\) must be replaced by one of degree at least \(e_k\). Each such deletion uses \(\Omega(\delta t)\) of the budget \(R\); so only \(O(1/\delta)\) are missing. Hence for all odd \(d\) in \([B_{q,\delta},(1-\delta)t]\) at least one degree-\(d\) point occurs, choosing \(B_{q,\delta}\) so its supply exceeds the deletion bound.
* Only \(O(1/\delta)\) chosen points can have degree \(>(1+\delta)t\), since each is at least \(\Omega(\delta t)\) above its corresponding \(e_i\). All chosen degrees are \(O(t)\).

Let \(A\) be the lcm of the chosen minority degrees. The lower inclusion gives all odd prime powers up to \((1-\delta)t\) except for the bounded initial range; the upper inclusion bounds \(A\) by the lcm through \((1+\delta)t\) times \(t^{O(1/\delta)}\). The prime number theorem in the Chebyshev form \(\log\operatorname{lcm}(1,\ldots,\lfloor x\rfloor)\sim x\) now gives \(\log A\sim t\); the powers of two omitted from the lower inclusion cost only \(O(\log t)\). The comparison is uniform over all minimizers (first take \(\rho\to\infty\), then \(\delta\to0\)).

Since a nonrational minority is present and all its degrees are \(<D\), the gcd of the whole mark degree list is one. The [exact minimum extension theorem](tournament_frobenius_hamilton_cycle_exact_minimum_extension_20261210.md) therefore makes the cycle extension the entire lcm, \(DA\). This proves the formula. The main structural feature is that the optimal completion does not use one large odd orbit: it buys as many distinct small closed points as the residue permits, with only an \(O(\log\rho)\) total slack after the cheapest such purchase.

## Sharper form: a Chebyshev clock with a sublinear deterministic error

In fact, if \(\psi(x)=\log\operatorname{lcm}(1,\ldots,\lfloor x\rfloor)\), then on the same high-probability event,
\[
 \log E_{\rm cyc}
 =\log D+\psi(t)+O_q(\sqrt t\log(2t)),\qquad t=\log_q\rho.
\]
To see this, put \(e=e_k\). The mass of points in all odd degrees below \(e\) is \(\asymp_q q^{e-2}\) for large \(e\), and the inclusive mass is \(O_q(q^e)\). Since \(S_k\) lies between those bounds and \(w=S_k+O(t)\), it follows that \(e=t+O_q(1)\). Any degree \(d<e\) with \(I(d)>R\) must occur: losing all of its points would force \(I(d)\) replacements of degree at least \(e\), costing more than \(R\). This gives all odd degrees from \(O_q(\log(2t))\) to \(e-2\). Their lcm already gives \(\psi(e)-O_q(\log(2t))\), using the elementary Chebyshev bound on the omitted initial range and removing powers of two.

For the upper bound, if \(j\) distinct selected degrees exceed \(e\), their excess above \(e\) alone costs at least \(2+4+\cdots+2j\), because all degrees are odd and every baseline degree is at most \(e\). Thus \(j=O(\sqrt t)\), and every such degree is \(O(t)\). Their total possible extra logarithmic lcm beyond \(\psi(e)\) is \(O(\sqrt t\log(2t))\). Finally the bounded shift from \(e\) to \(t\) changes \(\psi\) by \(O_q(\log(2t))\).
