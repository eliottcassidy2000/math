# A one-sided GRH transport certificate, with the older tricks in their proper places

**Status.** A new equivalent transport criterion for Dirichlet GRH, not an independent proof. The original Dirichlet result has [independent machine verification](https://math.mit.edu/~drew/shortgrh/). Here the purpose is to identify which older tournament and geometry techniques can compose into a different proof target. The oldest returns in the repository search were dated March 5, 2026.

## The prime-specific object: late receipts

Use \(\lambda_{d,q}(n)=\Lambda(n)(1-(n/d))1_{n\equiv1\bmod q}\), as in the [existing one-sided criterion](https://www.pmf.unizg.hr/_news/82685/grh.pdf#page=10). Write \(\mu([0,t])=\sum_{n\le t}\lambda_{d,q}(n)\) for actual receipts and \(\nu([0,t])=t/\varphi(q)\) for expected mass. For the proof's admissible pairs, its fixed-modulus prime number theorem gives infinite actual mass and convergence of the remainder constant. The centered remainder then satisfies
\[
R_{d,q}(X)=\int_X^\infty \frac{\nu([0,t])-\mu([0,t])}{t^2}\,dt.
\]
Thus lateness, not the absolute size of the discrepancy, is the positive cost in this one-sided argument.

A matching couples expected times \(a\) with actual times \(b\), retaining mass. In an oriented event board the pairs can be marked by which times they cover (and weighted by the transmitted mass); filling unused comparisons yields a tournament, but the matching is not an ordinary Hamiltonian-path count. At a cut t, expected mass before t can land in actual mass before t of size at most \(\mu([0,t])\). Hence every coupling has late-crossing mass at least \(\bigl(\nu([0,t])-\mu([0,t])\bigr)_+\).

**The earliest-to-earliest matching attains this lower bound at every cut at once.** Label mass by its rank \(u\), take \(a(u)=\varphi(q)u\), and take \(b(u)\) to be the generalized inverse of the actual receipt function. With that ordering the ranks that cross late are exactly those in \((\mu([0,t]),\nu([0,t])]\). The same argument explains why no early and late lots cross the same cut in this matching. On the real line, unlike on a phase circle, the nested prefixes give a common ordering that works for all cuts; no choice of a magical global section is needed.

There are two exact consequences. On any dyadic band, the minimum late exposure over all matchings equals
\[
D(Z)=\int_Z^{2Z}\bigl(\nu([0,t])-\mu([0,t])\bigr)_+\,dt,
\]
equivalently the sum of late masses times lengths of their outstanding intervals inside the band. And after the cutoff X, the minimum discounted late cost is the integral over matched lots of
\[
\left(\frac{1}{\max(X,a)}-\frac{1}{b}\right)_+.
\]
These formulas follow by integrating the indicator of \(a\le t<b\); they need no random-shell assumption. Discounted late cost bounds \(R_{d,q}(X)\) from above, since any early credit can only help. The noncrossing coupling minimizes this cost simultaneously for every cutoff X.

## Exact new sufficient-and-necessary budget

For every admissible pair in the established nonvanishing criterion (in particular \(q=18480 N,\ d\equiv q/2-1\bmod q\) prime), aim for
\[
D(Z)\ll_{q,d,\epsilon} Z^{3/2+\epsilon}\qquad(\epsilon>0).
\]
It implies the one-sided \(R_{d,q}(X)\ll_{q,d,\epsilon}X^{-1/2+\epsilon}\) by weighting each band \([2^jX,2^{j+1}X]\) by \((2^jX)^{-2}\) and summing the geometric series. The existing Landau criterion and the functional equation then give Dirichlet GRH. Conversely under Dirichlet GRH the fixed-modulus explicit formula for the finite character combination defining \(\lambda_{d,q}\) gives \(\mu([0,t])-\nu([0,t])=O_{q,d}(\sqrt t\log^2 t)\); integrate on the band to recover the budget. Thus the budget in this family is genuinely equivalent, though more one-sided and averaged than a uniform individual-interval discrepancy statement.

The budget is concrete. Between two actual receipt times the count \(\mu([0,t])=S\) is constant. The exact debt area over a subinterval \([l,h]\) there is
\[
\frac{(h-\varphi(q)S)_+^2-(l-\varphi(q)S)_+^2}{2\varphi(q)} .
\]
This is a sum of marked waiting areas, not a statistical covariance. It still needs a prime-specific estimate: delaying an entire balanced band's receipts to its end preserves both endpoint totals but creates quadratic late area. No general matching algorithm or sparse local table can avoid that example. The theorem guarantees the pairing, not its cost.

## What transfers from the archive

| Earlier thread | Trick retained here | What it does not give |
|---|---|---|
| [March 5: insertion harness](https://github.com/eliottcassidy2000/math/commit/c03aa6a81a3301aa32caf38b50ea6d72fe69eb), [same-day near-cancellation audit](https://github.com/eliottcassidy2000/math/commit/4b62fc72f435f9e38183cd54c60920932bb363) | Keep exact gain and loss as separate witnesses; independently test the split. Here: late and early transport stay separate. | The seven-vertex audit already warns that near-agreement is not an identity. |
| [March 6: period-two transfer](https://github.com/eliottcassidy2000/math/commit/29352803fd6148320fa97830c41fbb5348e68d76), [March arithmetic replay failure](https://github.com/eliottcassidy2000/math/commit/3f14637fb02012ac8dcdccd55fe1b2004f335f65) | Pass only a closed carry state; verify invariant computations independently with safe arithmetic. Here: track cumulative receipts plus cost, not anonymous layer sizes. | The finite transfer recurrence does not control the changing prime input. |
| [May: summand graph and named deletion/contraction](https://github.com/eliottcassidy2000/math/commit/56a798ab2cb7554c69136df5747b15352bfdfc48) | Cut where the marked event actually happens. Here: recompute exactly between prime-power receipts, not between arbitrary equal totals. | Neither a finding about small tournament depth nor a numerical match supplies large-scale coverage. |
| [June: Vitali wall](https://github.com/eliottcassidy2000/math/commit/5e0417912f708be1c3138f1c4f8beeb477f60cf0), [infinite staircase selector obstruction](https://github.com/eliottcassidy2000/math/commit/5e1a139b5e234f57a07fa7c85466f226e01c9ca4) | Distinguish local access from a single coherent selection. Here: use the fixed time order, not arbitrary rearrangement of shell addresses. | The selector obstruction is not the problem of existence of a monotone coupling on a line. |
| [September: square-sum reflections](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054), [odd-square cutoffs](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f) | Keep the exact ordered route and the finite window boundary. Here: square samples have the right resolution; do not identify residues with times. | Residue reachability and the exceptions 2,3,11 do not bound waiting area. |
| [October: phase-stream holdouts](https://github.com/eliottcassidy2000/math/commit/adcd7eed1fd24b13829a7805f79c671552385fa9), [December: common-phase annular pairing](https://github.com/eliottcassidy2000/math/commit/9199f13e52afee503a61eadc227edf010a4f8b0f) | Retain phase or labels across a comparison; validate on an unused range; pair signed pulses before pruning the signal. Here: compare planned and actual in one clock and audit the interval debt. | Common-phase averaging in lattice counts is not a prime-number estimate; a short permitted pairing still needs a cost bound. |
| [December: relay with neutral ports](https://github.com/eliottcassidy2000/math/blob/7dc20d5fbbe9a92299a716bdd320ca3f3aec85e6/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md), [Fibonacci/Haar shell certificate](https://github.com/eliottcassidy2000/math/blob/4b7a870feca0b3bb672fb27567e74b304fc25262/05-knowledge/results/fibonacci_shell_haar_grh_20261208/README.md) | Keep the ramified weight and separate exact algebra from the inequality. Orthogonality is guaranteed in the signed chart; pointwise minimality is guaranteed in the positive transport chart. | Neither chart supplies the unknown arithmetic bound by itself. |

The next concrete experiment is one-sided and reproducible: compute the exact interval debt from actual \(\lambda_{d,q}\), retain the worst bands out of sample, and look for a provable upper bound on the **duration times height** of late excursions. Even short lag on most arrivals is not enough unless the long-lag tail is paid for. Run `node replay.js` for an exhaustive 120-permutation matching control, the tail-discount identity, and the interval-cost recurrence.
