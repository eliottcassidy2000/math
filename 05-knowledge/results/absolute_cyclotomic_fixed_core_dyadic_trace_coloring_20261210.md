# Exact normalized dyadic trace cost for prescribed cyclotomic cores

After [the simultaneous height/degree bound](https://github.com/eliottcassidy2000/math/commit/69b67f46a571601e18cd0a97724e9b88051d95be) and [Euler's two-prime antidiagonal trace minimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796914419271249), consider a different constraint: the odd tag cores are prescribed, and only a power of 2 may be appended. This is useful when the odd coordinates already encode actual comparisons and cannot be rearranged. Working indices are coprime to all tag primes.

Let \(S\) be a nonempty finite set of distinct odd cores, with exponents in fixed odd auxiliary primes. Connect two cores in a graph \(G_S\) exactly when their exponent vectors differ in just one coordinate (differences of any nonzero magnitude count). Let \(D_t=|\operatorname{disc}\Phi_t|\).

The exact minimum over universally integrally separated tags \(t_d=d2^{a_d}\), \(d\in S\), of their worst normalized dyadic trace cost is
\[
\min_{(a_d)}\ \max_{d\in S}\frac{v_2(D_{d2^{a_d}})}{\varphi(d2^{a_d})}
=\max(0,\chi(G_S)-2).
\]
In particular all dyadic trace costs vanish if and only if \(G_S\) is bipartite. This is independent of the common odd working index as well.

## Proof

Integral separation of tags means that no pair can coincide after removing a single prime-exponent coordinate, by the cyclotomic reduction test. The projected cores are distinct. A pair already differing in two odd coordinates imposes no condition on the dyadic exponents. A pair differing in just one imposes \(a_d\ne a_{d'}\). Thus the exponents form exactly a proper coloring, with the available colors \(0,1,\ldots\).

For an odd \(d\), the dyadic valuation is \(v_2(D_{d2^a})=0\) for \(a=0,1\), and \(v_2(D_{d2^a})=(a-1)\varphi(d2^a)\) for \(a\ge2\). For example, use the tensor trace determinant of the cyclotomic rings at the two coprime conductors: the odd conductor contributes no dyadic valuation, and \(\Phi_{2^a}=X^{2^{a-1}}+1\) contributes derivative valuation \(a-1\) per conjugate. Since \(0,1\) are free, a cost cap \(L\ge0\) allows exactly \(L+2\) colors when \(L\) is an integer. Using colors \(0,\ldots,\chi(G_S)-1\) is optimal. The arithmetic and graph statements apply separately to every tag, not just the discriminant of their product.

## Two sharp consequences

* **Two odd axes:** regard a core \(q^b r^c\) as an edge between a vertex \(b\) on one shore and \(c\) on the other. The conflict graph is the line graph of this bipartite graph. Hence \(\chi(G_S)=\Delta\), the largest number of cores on any coordinate line. For a direct construction, add dummy vertices and, if necessary, parallel edges until a bipartite supergraph on equally sized shores is \(\Delta\)-regular; matchings saturate both shores by Hall's condition, and their iterative removal decomposes the regular graph into \(\Delta\) matchings. Restrict their edge labels to the original cores.
* **Three odd axes:** the coordinate-line bound ceases to suffice. Take the seven cores with exponent vectors in this cyclic order:
\[
000,\quad 001,\quad 011,\quad 012,\quad 112,\quad 102,\quad 100.
\]
Each vector differs in exactly one coordinate from its predecessor and successor and differs in at least two from every other. Every axis line meets the set at most twice, but its conflict graph is a chordless seven-cycle. The seven cores require a track with dyadic exponent at least 2, and the minimum worst normalized valuation is exactly 1. This obstruction is smallest among nonbipartite families with at most two cores per axis line: a triangle would use a single line three times; in any closed five-cycle each changed coordinate must change at least twice, so at most two coordinates are used. In a chordless cycle with only two coordinates, consecutive moves must alternate (successive moves in the same coordinate give a chord), ruling out length five. A shortest odd cycle is chordless, proving the claimed minimality.

If \(d2^{a_d}\le H\) is also required and the allowed dyadic cost is zero, the criterion is still explicit. Reject cores above \(H\), and force color 0 on all \(d>H/2\); all other cores may use either 0 or 1. A zero-loss bank exists exactly when each component is bipartite and all its forced cores lie in a common shore. For positive allowed loss, the same reduction gives a precise prefix-list coloring model: the list for \(d\) consists of integers \(a\) with \(2^a d\le H\) and \(0\le a\le L+1\).

This is a fixed-core comparison theorem. In contrast to the independent mark constructions, it can detect a genuine global incompatibility that does not show up on any one comparison axis. It does not assert the existence of projectors under powering at the auxiliary primes themselves.
