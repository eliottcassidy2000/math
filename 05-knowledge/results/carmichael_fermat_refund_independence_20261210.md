# Mixed Carmichael switches: an exact graph for Fermat-prime refunds

A mixed grade-one switch can remove old primes and add missing Fermat primes. This is different from [forcing a fresh prime by a positive insertion cascade](https://github.com/eliottcassidy2000/math/commit/9eb9e33cba7bcc3954de8e9122d9e22f2e27e738). The following test is exhaustive for this particular operation, works at unbounded odd valuations, and produces a weighted necessary condition for a hypothetical isolated minimum. It does not settle [Carmichael's original conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

## Exact marked deletion graph

Fix an odd preimage \(n\), let \(W\) be its prime support, and give each prime the grade \(w(p)=v_2(p-1)\). Let \(F\) be any finite bank of Fermat primes *absent* from \(W\) (one can take the known primes \(3,5,17,257,65537\) that are missing). They have \(p-1\) a power of 2. For every \(p\parallel n\) define
\[
  N(p)=\{q\notin W:\ q\ \text{odd prime},\ q\mid p-1\}.
\]
Discard \(p\) unless \(N(p)\subseteq F\). Join two remaining vertices \(p,r\) by an edge if \(p\mid r-1\) or \(r\mid p-1\).

**Theorem.** Every odd preimage of the same odd part obtained by removing old support primes \(R\subseteq W\) and adding only primes \(A\subseteq F\) is uniquely specified by
\[
 R\ \text{independent in the graph},\qquad
 N(R):=\bigcup_{p\in R}N(p)\subseteq A\subseteq F.
\]
Its exact grade shift is \(w(A)-w(R)=\sum_{a\in A}w(a)-\sum_{p\in R}w(p)\).

**Proof.** Adding Fermat primes does not consume odd factors. On each old row \(q\) the odd valuation released by removing the old Euler factors can only be refunded onto \(q\) itself. If \(q\) is removed, its old exponent above one must be zero, and no other removed prime can release any copies of \(q\): both would give a strictly positive valuation with no surviving source. This is precisely the exponent-one and independence requirement. On a row outside the old support, the refund is positive iff the row lies in \(N(R)\), and that row must be added to absorb it. Conversely, refund each released valuation onto its retained or new row, and add optional rows to exponent one. More explicitly, the exponent of surviving or new \(q\) is its old exponent (1 if new), plus \(\sum_{p\in R}v_q(p-1)\). These are the only possible exponents by the odd-part equation. Euler products give the stated grade.

For the known Fermat bank the costs are distinct powers \(1,2,4,8,16\). A grade-one repair for a particular \(R\) therefore has only one candidate \(A\): the set of bits of \(w(R)+1\). The candidate is valid exactly when those bits are available and contain all required marks. In particular this is a binary cover test, not a bound based on the number of removed vertices.

One can compute the entire restricted grade histogram without separately searching Fermat prime subsets: first form the marked weighted independence polynomial
\(I_G(z,x)=\sum_R z^{w(R)}x^{N(R)}\),
using \(x^S x^{S'}=x^{S\cup S'}\). The usual decomposition into sets that omit or contain \(p\) gives
\(I_G=I_{G-p}+z^{w(p)}x^{N(p)}I_{G-N_G[p]}\),
where \(N_G[p]\) is the closed graph neighborhood. For each term \(c z^k x^S\) substitute
\[
 c z^{w(S)-k}\prod_{f\in F\setminus S}(1+z^{w(f)}).
\]
This enumerates exact odd preimages in the specified family, with multiplicity one per pair of support sets.

## Weighted scarcity in every multiplicative band

Assume \(n\) is the unique minimum-grade odd preimage for its odd part and that its next grade has no preimage. Every nonempty independent \(R\) then satisfies
\[
            w(R)\le w(N(R))-2.
\]
Indeed, taking \(A=N(R)\) produces a distinct preimage, so minimum and uniqueness forbid shifts \(\le0\), and the missing next grade forbids shift 1.

Here is a consequence independent of the sizes or valuations of the original support. Fix a **nonempty exact** footprint \(S\subseteq F\), and \(Y>0\). Exponent-one primes with \(N(p)=S\) in the band \([Y,2Y\prod_{f\in S}f]\) are pairwise nonadjacent. If \(p\mid r-1\), then the distinct primes \(p\) and all of \(S\) divide \(r-1\), along with 2. This would force \(r\ge 2p\prod S+1>2Y\prod S\). Hence the **total grade** of those primes in any such band is at most \(w(S)-2\). For the omitted prime 5 no exponent-one prime can have exact footprint \(\{5\}\) at all. For omitted 17, every factor-34 band has at most two units of grade from private 17 suppliers. More generally, if \(v_5(D)=1\), the sole selected 5-supplier must either be squared or have an additional missing predecessor. None of these tests requires a bound on \(v_3(D)\).

## Exact arithmetic checks and scope

- The minimal rail with odd part 5 uses \(11\) at grade 1. Removing \(11\) and adding \(5^2\) gives \(\phi(25)=20=2\phi(11)\), a required-mark (not optional) repair.
- A genuinely simultaneous repair is \(n=3^2\cdot103\cdot613\). The two unit-exponent vertices have grades 1 and 2 and footprint \(\{17\}\); \(103-1=2\cdot3\cdot17\) and \(613-1=4\cdot3^2\cdot17\). They are nonadjacent. Removing both and inserting 17 refunds the old factors to \(3^5\cdot17^3\), with totients 374,544 and 749,088. Neither deletion on its own gives a grade-one repair in this Fermat-only family: the required grade of added primes would be 2 or 3, below that of 17. This example is an odd preimage, **not** a claim that it is the rail minimum.
- A separate exact totient sieve through \(\phi(n)\le2,000,000\) contained 132,638 rails with a unique first minimum. Of these, 4,895 had a grade-one single deletion with a nonempty required mark set, and one had a grade-one multiple deletion with a nonempty required mark set. In the latter case, \(n=251\cdot751\), odd part \(46,875\): remove both and add \(3^2\cdot5^7\), doubling 187,500 to 375,000. The scan is complete through that totient cutoff because at most seven distinct odd primes can divide such an \(n\): the eight smallest factors \(p-1\) already have product larger than the cutoff. Thus \(n\le\lfloor2,000,000\cdot(3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19)/(2\cdot4\cdot6\cdot10\cdot12\cdot16\cdot18)\rfloor=5,847,131\). The scan is a diagnostic for this limited family, not evidence of an isolated rail above the cutoff.

## Archive transfers and limitation

- [Session 60, Paley resonance sign law](https://github.com/eliottcassidy2000/math/commit/b9e12af4da31a55c52d8cb687702ac5537a8dfeb): terms with the same aggregate size need not combine. Here a divisibility edge forbids simultaneous refunds that are individually legal.
- [Session 555o, pinch-time reduction to the denominator sieve](https://github.com/eliottcassidy2000/math/commit/7fc6e34c43f9099759399442ec75ad3990d921c2): isolate exact divisor coverage before seeking a counting upgrade. Here the multiplicative band lets us rule out all internal divisor edges.
- [August’s depth-seven selector resurrection](https://github.com/eliottcassidy2000/math/commit/48b86e768c5e3518f1fd6fb1a4d613e0088c5a1d): feasible aggregate data need not lift to a response-compatible selection. Here the binary cost is only admissible if it includes every required mark.
- The new bounded-rank CRT cover discussion contributed the distinction between a private marked contact and a count of contacts. The Habiro simultaneous-repair discussion likewise prompted isolating shared repair marks. No density or transport theorem is imported.

The test does not include insertion of non-Fermat primes, removal of raised primes coupled to new non-Fermat debits, or arbitrary simultaneous changes. To capture those, the target rows released by deletions and consumed by additions must be compared as vectors, not just as a set of labels.
