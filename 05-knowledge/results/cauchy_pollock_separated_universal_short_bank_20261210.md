# One sparse, widely separated Pollock short bank

Fix \(1/3<\theta<1\). There exists a single set \(\mathcal B\subset\mathbf N\) of parameters, independent of the target, with the following properties.

* For every \(\epsilon>0\), \(|\mathcal B\cap[1,Y]|\ll_\epsilon Y^\epsilon\), and consecutive parameters \(b<b'\) in the bank satisfy \(b'-b\gg_\epsilon b^{1-\epsilon}\) for all sufficiently large \(b\).
* A density-one set of integers \(N\) admit at least \(c\log N\) different choices \(h\in\mathcal B\) with \(h\asymp N^{\theta/3}\), each occurring as the short parameter in an **exact** sum of five distinct positive tetrahedral values. All five indices are \(5\bmod6\), and the other four values are each of scale \(N\).
* In particular, a target may lose \(o(\log N)\) choices from this one preassigned bank, even after seeing the target, without losing every representation on the density-one set.

This does not give all targets, and does not make \(\mathcal B\) finite. It is a bank of individual short values added to four unrestricted long slots, not the prescribed binary quadratic families excluded by the [fixed scale-bank obstruction](https://github.com/eliottcassidy2000/math/commit/07919466e2b401c7cd5303c326a183ad96f13a60).

## Finite multicover with a separation cost

Work on the dyadic target cell \([X,2X)\), \(X=2^j\), writing \(P=X^{1/3}\), \(H=P^\theta\). Take the short support inside \([H,(1+\lambda)H]\) for a fixed \(0<\lambda<2^{\theta/3}-1\). The [diminishing fifth proof, including its short-choice corollary](https://github.com/eliottcassidy2000/math/commit/68d8546150a8bad865a9a9f04873e58e8a294a83), applies to any such fixed smooth positive interval used for the short weight. For any fixed \(0<\kappa<\theta/3\), all but \(O_{\theta,\lambda,\kappa,\epsilon}(X^{1-\min(\rho,\kappa)/3+\epsilon})\) targets have a set \(S_N\) of at least \(c_\kappa HP^{-\kappa}\) usable short parameters in that support; \(\rho>0\) is as in the cited theorem. The sets are defined by actual distinct-index representations.

Independently keep each short parameter with probability
\[
 \pi=\frac{A_\kappa P^\kappa\log X}{H},
\]
which tends to zero. Taking the constant \(A_\kappa\) sufficiently large, for every such \(N\) the expected number of hits is at least \(20\log X\). The binomial lower-tail bound gives failure probability at most \(X^{-3}\) for getting fewer than \(\lfloor\log_2 X\rfloor\) hits (increase \(A_\kappa\) if necessary). A union bound over at most \(X\) targets costs \(O(X^{-2})\).

The expected total retained bank size is \(O_\kappa(P^\kappa\log X)\). Its size is at most four times the expectation with probability at least \(3/4\). Finally, call a pair close if the two parameters are at distance below \(L=\lfloor HP^{-3\kappa}\rfloor\). There are \(O(HL)\) potential close pairs, so the expected number retained is
\[
 O_\kappa(HL\pi^2)=O_\kappa(P^{-\kappa}(\log X)^2)=o(1).
\]
The probability that all three conditions hold is positive. This gives a **fixed** separated bank of size \(O_\kappa(P^\kappa\log X)\), with at least \(j\) usable entries for each of the good targets. No claim of independence of the arithmetic sets \(S_N\) was made or needed.

## Diagonalization that gives a single bank

For a parameter \(\kappa_k=\theta/(8k)\), the finite result holds for all sufficiently large \(j\), with bank size eventually at most \(P^{2\kappa_k}\) and missing fraction at most \(1/k\). Use a slowly increasing integer \(k(j)\to\infty\) so both statements hold in each dyadic cell. Equivalently, for any fixed rational \(\theta\) one can do a finite exact selection in each cell: among \(k\le\max(1,\lfloor\log_2 j\rfloor)\), choose the largest \(k\) for which a subset passes the size and distance tests and gives at least \(j\) actual hits on a fraction \(\ge1-1/k\) of targets. Use rational outer bounds on the long box if implementing the exact classification of available tuples. Every fixed \(k\) is eventually feasible, so this rule also has \(k(j)\to\infty\); harmless finitely many cells can be ignored. This describes a computable, not necessarily efficient, choice in the rational case. The existence proof also works for irrational \(\theta\).

The short intervals of consecutive target cells are disjoint and separated by \((2^{\theta/3}-1-\lambda)H\). Take the union of the finite banks. Inside a cell the gaps are at least \(\lfloor H^{1-3\kappa_{k(j)}/\theta}\rfloor\); between cells they are comparable to the smaller shell scale. The stated gap property follows, and summing the finite sizes up to \(H\le Y\) gives \(\ll_\epsilon Y^\epsilon\) for every fixed \(\epsilon>0\). The missing fraction on each cell tends to zero, so summing the dyadic cells, including the last partial one, gives natural density one. The \(j\) retained witnesses in a cell are distinct and cannot be erased by fewer than \(j\) deletions.

The arithmetic input supplies polynomially many choices before thinning. The multicover step supplies only a logarithmic number afterward, and it says nothing about filling the original analytic exceptional set. A pointwise advance would need a new reason the four-term exceptional set cannot contain every short translate of one particular target; more dramatic thinning cannot address that failure.

## Research connections

Three fresh sources: [the structure-aligned compression calculation](https://github.com/eliottcassidy2000/math/commit/1a47d76a359e1c1706cc1eda5e5a8c626fcab915) motivated setting the compression scale separately for each cell; [the certified-bank independence audit](https://github.com/eliottcassidy2000/math/commit/bd280c91785a4b696a51999e937e7e2486e98f64) motivated keeping the distinction between guaranteed coverage of a selected universe and any claim outside it; [the Chan–Pak constructive audit](https://github.com/eliottcassidy2000/math/commit/1238cd5a46084277500a643c394b524cbdc900c1) distinguishes finite inventory coverage from a coherent long-range mechanism. The seminar's one-sided deletion and adversarial-apex models suggest insisting on a multicover rather than one hit; compatible-gcd density and finite transfer-precision observations reinforce checking the whole omitted mass instead of a reduced pattern. None gives a theorem about Pollock on its own.
