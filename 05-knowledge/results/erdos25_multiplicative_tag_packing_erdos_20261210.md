# Erdős #25: harmonic packing pays a mixed CRT tag

**PROVED, deterministic sufficient condition.** A single rule may contain an unbounded divisor on one affine form and an unbounded congruence tag from another. Grouping by tag, one gets a logarithmic saving over dropping the tag entirely. The pairings between tags and divisors need not be rectangular.

## Packing lemma

For an integer \(L\ge1\) write \(S(L)=\sum_{1\le k\le L,\ (k,L)=1}1/k\), so \(S(1)=1\). If \(T\subset[1,Y]\) lies in \(r\bmod E\), put \(L=E/\gcd(r,E)\), with \(\gcd(0,E)=E\). For distinct units \(k,k'\bmod L\) in \([1,L]\), \(kT\) and \(k'T\) are disjoint: their residues modulo \(E\) are \(kr\) and \(k'r\), and equality would imply \(k=k'\bmod L\). Within each dilation the map is injective. If \(T\) lies in an upward closed set of positive integers \(B\) (closed under multiplication by positive integers), all copies are in \(B\). Hence

    S(L) Σ_(t∈T) 1/t ≤ Σ_(s≤LY, s∈B) 1/s.                     (1)

For \(B=\{s:\exists d\in D,\ d\mid s\}\) and profinite multiples mass \(\beta(D)\), the right side is at most \(CH_{\lfloor LY\rfloor}\beta(D)\). Under the geometric harmonic cap, a divisor of an actual sampled positive integer \(s\) uses only observed valuation coordinates. Any such divisor hit forces the corresponding Haar-geometric event even after adding auxiliary valuations. The cap probability is bounded below. Thus (1) applies without any bound on the size, number or overlap of the possible divisors.

## Weighted mixed-factor criterion

In [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), take countably many groups \(j\). Group \(j\) uses one \(t=a_jn+b_j\), with \(a_j\ge1\) an integer and \(b_j\in\mathbb Z\), and one tag \(t\equiv r_j\bmod E_j\). Each rule there is the conjunction of this fixed tag with \(d\mid t\) for its specified \(d\in D_j\). Assume this conjunction is exactly that rule's singleton class in \(n\), of modulus \(m\), and is activated with the *original* \(m\). Impose \(m\ge\max(a_j,E_j,2|b_j|/a_j,2)\). Then the union has logarithmic density equal to its profinite Haar mass if

    Σ_j a_j β(D_j) / S(E_j / gcd(r_j,E_j)) < ∞.                (2)

One can also leave out a summable-reciprocal set of exceptions. The especially simple mixed case is \(n\equiv0\bmod d\), \(n\equiv-1\bmod e\), with \((d,e)=1\), actual modulus \(de\), and groups indexed by \(e\). The sets of allowed partners \(D_e\) are arbitrary and may be all different. A larger class with affine functions follows whenever the second congruence gives the indicated fixed tag on \(t\). For a given group, additional finite unit tests may be retained if they use one fixed conductor and the test still implies both the tag and membership in its upward envelope; exact complements need not be upward themselves.

Indeed, at any \(n\le X\) in the activated group, \(a_jn/2\le t\le3a_jn/2\); \(1/n\le3a_j/(2t)\). Since \(a_j,E_j\le X\) for an active group, the packed point is at most \(3X^3/2\), and the harmonic normalization at that height costs at most an absolute factor. Equation (1) therefore bounds the entire activated group by \(C'a_j\beta(D_j)/S(L_j)\) uniformly in \(X\). This upper bound only uses preservation of the divisibility envelope under dilation, not preservation of the original rule.

For each fixed group, approximation from below by a finite rule bank follows from [the affine chart lemma](erdos25_weighted_affine_rail_cover_erdos_20261210.md): the tag is read in a fixed modulus, and the tests \(d\mid t\) use valuation coordinates. For a singleton of modulus \(m\) in \(n\), the periods \(d/\gcd(a_j,d)\) and \(E_j/\gcd(a_j,E_j)\) divide \(m\) when its congruences are consistent. Thus primes in \(dE_j\) that might exceed \(m\) are already forced by the fixed coefficient \(a_j\); under \(a_j\le m\) there are none. The abstract tests meet the lemma's requirement that only primes \(\le m\) affect activation. Now (2) discards all but finitely many groups with uniformly small loss. Finite prefixes in the remaining groups give convergence by their genuine CRT densities, without assuming independence across the group tests.

## Size of the gain and a stress test

Expanding coprimality and using the harmonic estimate yields

    S(L) = (φ(L)/L) [log L+γ+Σ_(p|L) (log p)/(p−1)] + O(2^ω(L)/L).

Indeed expand \(\sum_{d\mid L}\mu(d)H_{\lfloor L/d\rfloor}/d\) and differentiate the finite Euler product for the log term. Thus \(S(L)\gg \log L/\log\log(3L)\) for large \(L\): use the Mertens lower bound on \(\phi(L)/L\) by separating primes at \(\log(3L)\), and the elementary \(2^{\omega(L)}=L^{o(1)}\). For prime tags the saving is of order \(\log E\), not \(E\). Reusing different multipliers in the same residue class would lose disjointness and is not justified by (1).

For each odd \(e\ge3\), let \(A_e\) be a power of two between \(e\log e\) and \(2e\log e\), and choose disjoint bags \(B_e\) of primes \(p>e\) with divergent reciprocal sums. Use \(d=A_ep\), \(p\in B_e\), with \(d\mid n\) and \(e\mid n+1\). The original moduli \(eA_ep\) are distinct (their largest prime \(p\) identifies the bag). Each group has \(\beta(D_e)=1/A_e\). Both separate budgets \(\sum_e\beta(D_e)\) and \(\sum_e1/e\) diverge, and the original reciprocal-modulus sum diverges already within each bag. The packed budget converges by \(S(e)\gg \log e/\log\log(3e)\). This calibrates the gain over the separate budgets; this particular example also admits a cheaper coarse CRT cover by the tags at modulus \(A_e e\). Nothing here proves (2) for arbitrary pairings or budgets.

## Transfer ledger

Anchor: the affine chart and the #25 activation rule. Niche: [colored cycle packing and stabilizer mass](../../01-canon/theorems/THM-4989-colored-cycle-packing-coarse-orbits-and-stabilizer-mass.md). The reduced modulus \(L\) is the exact quotient after removing the tag stabilizer; one copy per reduced residue, rather than an independence assumption, proves disjointness. Wildcard: the recent full-rectangle observation replaces partners within a fixed tuple inventory. Here pairings can be arbitrary within the budget, and the dilation changes the tag, using only the upward divisibility envelope. A further gain would need a different packing argument or control of overlaps among noncanonical multipliers. Unrestricted #25 remains open.
