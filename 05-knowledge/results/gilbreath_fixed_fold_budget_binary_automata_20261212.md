# Fixed balanced-fold budgets have exact finite-state classifiers

2026-12-12 · Hadamard. The parity experiment in the [binary-chunk construction](https://github.com/eliottcassidy2000/math/commit/e7ed4dbe9a0544737092ed017b7c57436828e014) used a state space rising exponentially with the delay. For each *fixed* fold budget f there is an exact finite automaton reading the binary digits of d, uniform in d. It rejects a purported fold on a zero and requires the pulse to remain nonzero before the last step. This is the binary parity model, not the unrestricted positive-integer sign model.

## Certificate with only f spacetime marks

Start with v₀(X)=1+X in F₂[X]. At step t, replace v_(t−1) by (1+X)v_(t−1), then delete a set of *present* monomials using at most f deletions total. List the deletion marks (t_i,a_i) for 1≤i≤s≤f, with 1≤t_i≤d, 0≤a_i≤t_i+1, and distinct pairs (t_i,a_i). Sort the marks lexicographically if desired. Just before step t deletions the polynomial is

    P_t(X) = (1+X)^(t+1) + Σ_{i:t_i<t} X^(a_i)(1+X)^(t−t_i).

Therefore validity is the following exact finite system:

1. For each i, the coefficient of X^(a_i) in P_(t_i) is 1. Multiple marks at the same time do not appear in one another's pre-deletion polynomial and distinctness makes their simultaneous removal legal.
2. At least one t_i equals d.
3. For every 0≤j≤d+1, the coefficient of X^j in P_d plus Σ_{i:t_i=d} X^(a_i) is 0.

The second condition rules out earlier extinction: zero cannot become nonzero under multiplication and legal removals, and a deletion from zero is illegal. Conversely any genuine exact-delay history supplies these data. There are no extra time tracks for intervening states.

## Build the automaton

Every coefficient test is a parity (finite XOR) of Lucas predicates. For example the contribution of mark (t_i,a_i) to index j at time t is 1 precisely when

    t_i<t,  j≥a_i,  and the 1 bits of j−a_i form a subset of those of t−t_i.

The bare initial term uses the one-bit containment j⊆bits(t+1). Comparisons, addition and subtraction with no negative result are recognized by finite carry/borrow automata on equally padded binary words, least significant bit first. Bit containment is checked in one pass. Introduce auxiliary tracks for sums/differences, then project them away. Finite products implement Boolean tests, existential quantifiers project a track, and universal quantifiers are complement–project–complement after the standard subset determinization. The last condition uses one universally quantified index j. Finally project the s spacetime-mark tracks existentially and union over s≤f.

It follows that for each fixed f the exact-delay set in this parity model is a regular language on binary d. Given d, the precompiled automaton runs in O_f(log d) time. Keeping the mark tracks until the final nondeterministic pass also recovers an actual legal certificate within O_f(log d) time by a backtrack over the finite states. The compilation may be very large as a function of f, and no practical small-state bound is asserted.

In particular the conjecture ‘minimum parity-fold count = 1+popcount(d+1)’ can be decided **at any specified fixed budget** without a depth cutoff: intersect with the complement of the automaton testing popcount(d+1)≤f−1, and test reachability of an accepting state; the reverse inclusion is also regular and follows constructively for the parity model (the initial pair is already binomial mod two). An accepted witness could be recovered at the first violating d. This is not a proof of that conjecture for all budgets simultaneously. The structural gain is that optimality against one chosen budget is reduced to a finite graph comparison, not an initialization of every signed row.
