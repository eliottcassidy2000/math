# When a transport analogy transfers a proof: Snaky, Collatz, and the elliptic frame

2026-12-09. Extends the [physical Snaky honeycomb](../snaky_nonbacktracking_collatz_lift_20261208/README.md), [mod-19 carry switch](../snaky_collatz_19_shortest_carry_switch_20261208.md), [Snaky mask and residual strategies](../snaky_ordered_words_and_fork_cards_20261207/README.md), and [elliptic frame and integral marks](../absolute_shtuka_tournament_elliptic_marks_20261209/README.md). Scope: an exact transfer of a local commutator mechanism and a real obstruction on the actual packet families. No new Maker–Breaker strategy, no universal Collatz conclusion, no absolute shtuka definition.

## 1. The same commutator, at two different primes

In chronological word order use P=E^6 O^6 E^12 and Q=O^6 E^18, where E is shortcut halving and O maps x to (3x+1)/2. Each six-letter uniform lap returns to the marked starting position and incoming edge of the physical Snaky placement honeycomb. Thus P,Q close the same geometric loop data and have the same affine slope a=729/2^24. The latter follows by six odd steps and 24 divisions. But the intercepts are
\[
 b_P=665/2^{18},\qquad b_Q=665/2^{24}.
\]
Their difference is \(665\cdot63/2^{24}\). Since \(665=5\cdot7\cdot19\) and \(63=3^2\cdot7\), the first difference is at depth 1 at 19 and depth 2 at 7. Also v_7(a−1)=v_19(a−1)=1. This last statement is a direct check mod 49 and 361; indeed 729−2^24 is 35 mod49 and a nonzero multiple of 19 mod361 (equivalently a≡39 mod361). At 7 both of the original six-step laps are identity mod7, so their commutator pays twice. At 19 only one of the initial lap deviations pays; the shared suffix fixes the final slope without changing the valuation of the difference.

For P_0=P, Q_0=Q and chronological P_(j+1)=P_jQ_j, Q_(j+1)=Q_jP_j, the intercept difference is multiplied, up to sign, by \(a^{2^j}-1\). Consequently it has exactly valuation \(j+1\) at 19 and \(j+2\) at 7, by the odd-prime lifting formula. The words preserve length, odd count, Snaky closure, and earlier carry digits. This explains the specific 7/19 difference by the factors of the swap, rather than either number's occurrence in another census.

## 2. What can be transported to the elliptic case

Write P=I+p^h X, Q=P+p^r Y, with r>h. The exact identity
\[
      PQ-QP=p^{h+r}[X,Y]
\]
is the matrix version of the swap. If p is odd and X mod p is split with distinct eigenvalues, the operation [X,·] is diagonal on the off-diagonal entries in its eigenframe, with nonzero factors ±(λ_1−λ_2). An off-diagonal leading difference therefore survives repeated swaps: the next base matrix is I+p^h(2X) mod p^(h+1), and induction gives exact difference depth r+jh. A determinant-one control is P=diag(1+p,(1+p)^(-1)), Q=P(I+p²E_12). The conclusion is about transport in a marked frame, not every pair of local Frobenius operators. In a scalar leading frame the leading commutator always vanishes; for a nilpotent 2×2 leading X the iterated adjoint vanishes after at most three applications, so this particular leading-order argument cannot continue indefinitely.

On the level-11 comparison chart, the split mod-13 Frobenius at 2 supplies ordered eigenlines; an operator with the irreducible Frobenius polynomial at 3 has nonzero off-diagonal entries in that frame. The same elementary off-diagonal calculation explains why commuting them loses data. This is a good design for a marked comparison, not evidence that artificial near-identity matrices P,Q are actual Frobenius lifts. The polynomial or point count of each observer separately does not determine the commutator.

## 3. Where the transfer stops: exact least-address escape

The first bits of P_0,Q_0 differ, so the first bits of P_j,Q_j differ at every stage. Their legal parity cylinders remain disjoint already mod 2. Thus more and more 7- or 19-adic agreement does **not** make the swaps available to the same positive seed. The 2-adic legality and odd-prime carry readouts are independently marked.

A stronger result uses a real bound, not just this first conflicting bit. For any concatenation of L of the two 24-step packets, set B=665/2^18 and β=B/(1−a)<1. A positive integer realizing that word obeys
\[
 1\le T^{24L}(x)\le a^L x+\beta(1-a^L),
 \qquad x\ge(1-\beta)a^{-L}+\beta .
\]
The first inequality is positivity, the second iterates the affine upper envelope. The address lower bound holds for every choice of the L packets. In particular the least positive representatives of the recursive words, L=2^j, escape at least as fast as a^(−2^j). There is no stabilized positive address that realizes an infinite sequence of these packets; indeed no ordinary integer realizes one, since the same absolute-value envelope would eventually force the integer state to zero, which cannot follow a word with odd steps. This excludes a concrete family of infinite control histories without making any assertion about arbitrary Collatz orbits.

## 4. A practical transfer test

1. Keep the state and the legal moves. Snaky placement overlaps and Maker–Breaker legal moves are different. A closed geometric walk does not produce a game strategy. The existing [ordered Snaky result](../snaky_ordered_words_and_fork_cards_20261207/README.md) keeps the actual residual cells; masking intermediate cells is where its geometric commutator comes from.
2. Keep the same reference for the readout. Compare transports on one marked fibre, not independently relabeled spectra; for Collatz keep the actual dyadic address and not just which odd-modulus fibre it belongs to.
3. Prove the witness survives refinement. The switch calculation transfers because multiplication respects the valuation filtration. The existential conclusion does not transfer: its proof needs a real height bound or a common integral object, and a game needs a legal strategy against all replies.

Thus the reusable mechanism is **ordered composition with a preserved filtration and a separately verified witness**. A match of shapes, counts, or low-order invariants supplies none of those three on its own. The replay verifies the 7- and 19-adic depths through eight stages in exact integers.
