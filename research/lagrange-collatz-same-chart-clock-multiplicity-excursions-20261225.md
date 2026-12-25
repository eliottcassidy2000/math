# Quantitative carry and clock multiplicity on growing checkpoint charts

This strengthens the [same-chart convergent-scale argument](https://github.com/eliottcassidy2000/math/commit/7aa30000ec3a63d8d12fb98db31db4e087f42962) using the [translated entropy bound](https://github.com/eliottcassidy2000/math/commit/9b36f9c652fc67b6f55b5334234255347a695872) twice. It uses the monotonic drift of the log ratio on a polynomial or rational chart, not just an upper bound on its derivative.

Suppose distinct checkpoints \(x_i\), in forward order on a positive Collatz orbit, are given by a finite bank of growing rational functions \(P_\nu(i)\) with positive leading coefficient. Polynomials are included; bounded charts cannot occur at arbitrarily large indices because the integer checkpoints are distinct. Let \(h=H_2(\log_3 2)\) and set \(B(M)=M^{1/h}(\log M)^{1/(2h)}\).

**Conclusion.** On every sufficiently large shell \([M,2M]\) with \(M\) a convergent denominator of \(\log_2 3\), a positive fraction of the disjoint same-chart returns have at least \(cB(M)\) shortcut steps. Each such return has span \(\gg M^{1/h^2}(\log M)^{(1+h)/(2h^2)}\). A positive fraction reach height at least \(c'M^{(1+1/h)/h}(\log M)^{(1+h)/(2h^2)}\), with numerical exponents \(2.16081784868\ldots\) and \(1.08040892434\ldots\). The same height conclusion follows for raw-map checkpoints: map a skipped endpoint to its half and retain the dyadic label (shortcut or skipped) as part of the chart. An image can occur twice consecutively; separating blocks by one spare original checkpoint guarantees disjoint image intervals, and equal image endpoints cannot occur within a same refined-chart pair. Each shortcut intermediate belongs to the corresponding raw return interval, except possibly its final endpoint.

**1. A quantitative carry allowance.** Partition the shell of shortcut checkpoints into disjoint blocks of \(S+1\), where \(S\) is the number of charts, and keep one same-chart pair per block. There are at least \(c_0M\) disjoint returns, with index difference \(1\le s\le S\). Write \(Y=aB(M)\) for a small fixed \(a>0\). Applying the orbit-count bound below \(Y\), at most \(C a^h M\) returns meet a site below \(Y\), which can be made at most \(c_0M/4\). Among the remaining returns the total base-two carry satisfies
\[
\sum_{\text{returns}}\sum_{\text{odd }u\text{ in return}}\log_2(1+(3u)^{-1})
 \ll \sum_{\substack{u\text{ on orbit}\\u\ge Y}}\frac1u
 \ll Y^{h-1}/\sqrt{\log Y}\ll M/B(M).
\]
The second inequality is dyadic summation of the entropy count, since \(h<1\); constants may depend on \(a\). Discard at most another \(c_0M/4\) returns to make each remaining carry at most \(C_0/B(M)\).

**2. A clock pair can serve only so many returns.** Set \(\alpha=\log_2 3\). For a retained start at counter \(i\), chart \(\nu\), gap \(s\), odd count \(k\), and shortcut length \(L\), the exact physical identity is
\[
\Phi_{\nu,s}(i):=\log_2(P_\nu(i+s)/P_\nu(i))=\alpha k-L+e,\qquad 0\le e\le C_0/B(M).
\]
A growing rational function has \(P_\nu(u)\sim c_\nu u^{d_\nu}\) with positive integer degree difference \(d_\nu\). Differentiating its logarithmic derivative at infinity gives \(\Phi'_{\nu,s}(u)=-(d_\nu s/\ln 2)u^{-2}+O(u^{-3})\). Thus each fixed chart, gap and pair \((k,L)\) can serve at most \(O(1+M^2/B(M))\) start indices. In addition \(|\alpha k-L|\ll 1/M\), because \(\Phi=O(1/M)\) and \(B(M)/M\to\infty\). In any block of \(M\) consecutive integers \(k\), the circle phases \(\alpha k\bmod 1\) have spacing at least \(1/(2M)\) by best approximation of the second kind at the preceding convergent. Hence only \(O(1)\) per block meet this phase test, each with at most one possible \(L\). Through \(k\le K\), there are \(O(1+K/M)\) candidate clock pairs.

Consequently \(k\le K\) accounts for only \(O((1+K/M)(1+M^2/B(M)))\) retained returns. Here \(M^2/B(M)\to\infty\) but is \(o(M)\). Taking \(K=bB(M)\) with fixed sufficiently small \(b>0\) leaves \(\gg M\) returns with \(L\ge k>K\). No bounded macro menu is needed.

**3. Invert the physical counts.** An individual return supplies \(\gg B(M)\) distinct states, so the translated window count gives span \(\gg B(M)^{1/h}(\log M)^{1/(2h)}\). All long returns still staying below the proposed common peak would collectively use disjoint sets of \(\gg B(M)\) states per return. With the peak constant small enough the entropy count beneath it is less than a fixed small fraction of \(MB(M)\), so \(\gg M\) returns cross that peak.

This does not exclude arbitrary intermediate excursions or a general halting-machine simulation. In particular the clock multiplicity argument needs a nonzero \(u^{-2}\) drift of the named ratio; a bound on the absolute logarithmic derivative alone does not supply it.

Archive lenses: [FormalRank](https://github.com/eliottcassidy2000/math/commit/20d6c0a539f4466b4939ce1c128bae8684885183) uses additive log evidence, here split into exact clock and positive carry; [finite-value gaps beyond residues](https://github.com/eliottcassidy2000/math/commit/0d181b43d51f4d5f9031045961a41beca6bf8151) suggests keeping a literal value separation after a residue test; [directed deletion–contraction](https://github.com/eliottcassidy2000/math/commit/d9a2d544e4616784fcfbc787ccc466871f4e401e) is the bookkeeping analogy for discarding low-site returns before aggregating the disjoint survivors, not a theorem applied here.
