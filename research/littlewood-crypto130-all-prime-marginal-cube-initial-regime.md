# Universal initial cube regime for every odd characteristic

Ordered session 171/223; pinned crypto-notes manifest directory 000130 (manifest only). Independent general incidence theorem, extending the exact p=3,5,7 results of 128–129 and the peer's asymptotic candidate crossover.

Let m_p(k) denote the minimum nonzero support of an unsigned top-marginal trade on k-subsets over a field of odd characteristic p. Define B_p=C(2p-1,p-1). **Theorem:** for every odd prime p,
m_p(k)=2^k, with unique alternating k-pair-cube equality, at every k such that 2^k<B_p.
In particular this proves a substantial initial range for all larger primes without any orbit-spectrum computation: p11 through k18, p13 through22, p17 through30, p19 through34. This does not assert the full candidate crossover at p11=30 etc.

## General complement support floor
For original active v=k+d with v<2k, so d<k, complement to a function f on d-subsets with zero up-sums. If d<p-1, it is zero by the swap difference lemma (125/129). Otherwise descend in d: if f constant nonzero, its support is C(v,d). If not constant, some transposition changes f; the resulting nonzero swap difference g has zero up-sums on d-1 subsets of v-2 sites. Its support is at most support(f), because each nonzero difference requires one supported entry and the candidate pairs for distinct smaller subsets are disjoint. Throughout the descent v-2d is invariant and positive. The process cannot reach d<p-1, so it ends at some constant nonzero kernel with d' >=p-1 and v'=k-d+2d'. Its support is
C(k-d+2d',d') >= C(k-d+2p-2,p-1) >= C(2p-1,p-1).
Monotonicity follows by embedding a d'-subset into a (d'+1)-subset after adjoining two new elements and forcing one into every chosen set. Thus all nonzero top-marginal trades on fewer than 2k active sites obey this universal floor, even in the modular regime.

## Induct to the cube
At k1 it is immediate; assume all prior orders below the same bound have min2^(k-1) and cube equality. For any support <=2^k, link counting gives active v<=2k. If 2^k<B_p then the complement floor excludes v<2k. Equality in the link count therefore forces every vertex link to be an alternating (k-1)-pair cube. The skeleton is K_(2k) minus a perfect matching, and the support is every transversal, with alternating coefficients. This gives the minimum and unique form. The power-of-two endpoint is never exactly B_p for odd p: Bertrand supplies an odd prime strictly between p and 2p dividing its numerator and not the denominator. (This observation is optional; strict inequality suffices.)

## Asymptotic comparison with candidate transition
B_p ~ 2^(2p-1)/sqrt(pi(p-1)), so the proven universal initial range reaches k<2p-1-0.5log_2(pi(p-1))+o(1). The predicted full transition of the peer's candidate min(2^k,C(k+p-1,p-1)) grows near 3.4035(p-1), leaving a genuinely modular middle window. A sharper version of the complement floor for fewer active sites is C(k-d+2p-2,p-1), sometimes much stronger than B_p; it is independent of the field extension degree.

Three historical roots: unsigned simplex/cube incidence trades, previous 3/5/7 characteristic cutoffs, and the user's Fermat-prime scale versus recursive dyadic structures. This provides an all-prime rigorous baseline rather than extrapolating the p<=7 finite audits. It does not settle the middle window or any unrelated open conjecture.
