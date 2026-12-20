# A smaller span for strict seven-site deletion obstructions

The [strict seven-site CRT obstruction](https://github.com/eliottcassidy2000/math/commit/55162da9dc928ac44fe9f59ce654975c9e6b81d2) prescribes starts and scales at every prime up to \(7R\). Only the designated primes need distinct modular prescriptions. Carry *just those* by CRT, then sift the remaining translation coordinate, holding the marked guard intact.

For all sufficiently large \(R\) there are all-mask-admissible banks of \(R\) disjoint strict seven-site guards with the following guarantees:
- Span \(\exp(O(R\log\log R/\log R))\), and every admissible full-union subbank loses \(\Omega(R\log\log R/(\log R)^2)\) names. This is still the sharp order in the unbounded model, now in subexponential span.
- Span \(R^{O(1)}\), and every admissible full-union subbank loses \(\Omega(\log R/\log\log R)\) names. Here the obstruction uses deterministic balanced fibers; no random choice of the incidence model is needed.

Neither statement reaches the nearly linear spans of minimally sized disjoint guard banks.

## A CRT frame plus a translation sieve

Start with the marked sets \(S_0=\{0,2,6,7,10,12\}\) and \(S_1=\{0,2,6,9,10,12\}\). Designate primes \(p\in[x,2x]\), \(x>12\). Use [the strict-guard lift](https://github.com/eliottcassidy2000/math/commit/55162da9dc928ac44fe9f59ce654975c9e6b81d2): at each designated prime give its unique controller start \(-7/2\) and scale \(1/2\) modulo \(p\), and give every noncontroller scale zero and one ordinary start residue in \(2,\ldots,p-1\). Each chosen mask misses 0 or 1 there.

Let \(Q=210\prod_{x\le p\le2x}p\). At \(2,3,5,7\), prescribe scale zero and start one. CRT gives starts \(a_i\in[0,Q-1]\) and strictly positive scales \(s_i\le Q\). To place the \(i\)-th guard, replace its start by \(a_i+Qt\) with \(t\) in a dedicated interval of \(B=R^{C}\) integers, using every other block of size \(B\). For every undesignated \(7<p\le7R\), its seven possible sites now avoid residue zero exactly when \(t\) avoids a set of at most seven residue classes mod \(p\), since \(Q\) is invertible there. Bundling the conditions for this one guard into a sieve does not change its assigned residues at any protected prime.

For clarity, the [fundamental lemma of the combinatorial sieve, Theorem 3.6 in Ford's notes](https://ford126.web.illinois.edu/sieve2023.pdf#page=38), gives a survivor for \(C\) an absolute large constant, uniformly in the scale and start already prescribed. For squarefree \(d\) supported on the sifting primes the local count is \(B\nu(d)/d+O(\nu(d))\), with \(\nu(d)=\prod_{p\mid d}\nu(p)\le7^{\omega(d)}\). The local factors are bounded below in product by \(\gg(\log R)^{-7}\), and the sieve dimension is bounded by seven, uniformly even when some primes are omitted. At level \(D=(7R)^u\) with \(u\) sufficiently large fixed the lower-bound sieve main term is \(\gg B/(\log R)^7\); its error is \(O(D(1+\log D)^6)\). Choose \(C>u+2\). Gap widths \(\le12Q\) fit the spacing left between blocks, and the total span is \(O(QRB)\). All undesignated primes now have full-union holes; \(p>7R\) are automatic.

## Two choices of designated interval

For \(x=\lfloor R\log\log R/(100\log R)\rfloor\) retain Euler's independent random balanced fibers. The modular incidence constraints used for the lower bound are unchanged by the sieve shifts. With \(N\asymp x/\log x\) designated primes, those fibers prevent every deletion of at most \(\lfloor N/2\rfloor\) guards. Chebyshev gives \(\log Q=O(x)\), so the stated subexponential span follows.

For \(x=\lfloor\log R\rfloor\), use any balanced assignment of the \(R-1\) noncontrollers to the \(p-2\) ordinary residues independently at each designated prime. Every ordinary fiber has size at least \(\lfloor(R-1)/(p-2)\rfloor\gg R/\log R\), greater than \(N\asymp\log R/\log\log R\). Deleting fewer than \(N\) guards cannot empty any ordinary fiber; some designated prime also retains its controller, so the full union covers that prime. Conversely deleting all \(N\) controllers gives a full-union admissible subbank. Thus the loss is exactly the number of designated primes in this polynomial-span example.

Within this particular modular lift, a scale on any of the \(R-N\) noncontrolling guards is divisible by \(Q\), so one cannot shrink the span of this lift below \(12(R-N)Q\). In particular, the residue assignment that protects the larger loss forces a subexponential scale in this chart. This is not a lower bound for other local encodings, and no consecutive-prime realization is deduced here.

## Three atlas transfers

- [The radix/CRT observation-layer separation](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) suggested separating the hard residue prescription from the remaining free coordinate.
- [Integral scale calibration](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c430f6eb6aa0a5f48ad1662c213a9e8049c51e67/sources/project04-coherent-tower-finite-precision-scale-calibration.md) distinguishes a unit scale at its designated place from a collapsed image elsewhere; here an integral scale implements both while keeping the physical guard strict.
- [Guard placement and retiming](https://github.com/eliottcassidy2000/math/commit/11c9a2a6922985d9c5ca035abc301aa6203f8e1c) underlines that moving a complete guard preserves the local fold but not arbitrary wheel data. The \(Q\)-spaced shifts preserve the exact wheel constraints needed for the obstruction.
