# A203069: a sharp finite window and two displacements per isolated prime

In the [OEIS greedy sequence A203069](https://oeis.org/A203069), start at 1 and take the least unused positive integer that gives an odd composite sum with the preceding term. Write a(n) for its term at position n. A 4,826-state certificate below independently verifies the reported sharp bounds |a(n)−n|≤8 and |a(n+1)−a(n)|≤11. Only divisibility by 3,5,7 and consistency of repeated tests are used after the short exact prefix. This is a complete finite state check, not a prefix search. There is also a number-theoretic consequence: with π the prime-counting function,
```
#{n<=N : a(n) != n} = 2 π(2N) + O(N/log^2 N).
```
An isolated odd prime contributes two displaced terms, while displacements of magnitude more than two occur only near the exceptional clusters of close primes.

## The certificate and coverage

Parity alternates, so every possible displacement is even. Before step n store occupancy of [n−8,n+8], the preceding displacement, and the prime/composite decisions already queried in the odd-sum window [2n−17,2n+15]. The last window contains all candidate sums under the displacement bound. Its lower edge is over 7 from n=13 onward, so residues divisible by 3,5,7 are forced composites and the residue clock needs only n mod 105. For an unclassified sum the machine explores both the composite choice and the prime rejection, recording that choice before later queries. An older discarded test can never recur because the lower edge increases at every step.

The machine checks that on **every** branch a choice is made within the window; the oldest position n−8 is used by the end of the step; and the jump bound is respected. Thus its computation verifies an inductive invariant for the actual prime stream. In particular no integer remains unused forever. The finite prefix gives a(5)=13 and a(10),a(11)=16,5, so both constants are sharp. The coverage statement also has a separate elementary density-zero proof; the state certificate is needed here for the much stronger locality statement.

[Standalone replay](../../research/replays/a203069-sharp-window.js). It starts by trial division through step twelve and checks all reachable states. Its initial state is (13,2463,0,182,329); the latter entries encode occupancy, preceding displacement index, known primes, and known composites.

## Prime-free reset, and the isolated-prime transposition

Suppose no prime appears among the candidate sums for steps t through t+7. The sequence then picks the least unused integer of the required parity in each of those eight steps. Every earlier chosen number is ≤t+7 by the sharp width. Thus all positive integers through t+7 are used by the end of these steps: in each parity, the number of unused places at the start equals the number of selections of that parity in those eight steps, and the least-unused policy fills those places first. If the next step also has no prime in its window, it chooses its natural value. In particular a displaced term at n>=21 requires a prime in [2n−33,2n+15], the union of the sum windows for steps n−8 through n.

Call an odd prime p=2m+1 isolated if there is no other prime within distance 128. The reset described above makes the sequence exactly natural, with no backlog, before it reaches this prime. For instance the windows through position m−20 contain no prime in the eight-step reset there, and from there to m the natural choices never meet p. At step m+1 the natural choice is blocked. The four outputs through recovery are
```
positions:  m+1, m+2, m+3, m+4
outputs:    m+3, m+2, m+1, m+4.
```
After that, natural order continues throughout the neighborhood relevant to p. Thus p contributes exactly a transposition of m+1 and m+3. Any term whose neighborhood contains an isolated prime must lie in this local calculation (or its untouched surrounding interval). The 128 choice is only a safety buffer, not a sharp constant.

By the fixed-gap prime-pair upper bound from the [Selberg sieve, e.g. Tao, Appendix A](https://arxiv.org/abs/0802.3361), only O(N/log² N) primes below 2N+O(1) have another prime within this fixed distance. Summing the fixed-gap bound over the finitely many possible gaps, these clustered primes can account for only O(N/log² N) exceptional positions because the reset window is bounded. All other displacements are the two per isolated prime; the finite endpoint effects are O(1). This proves the displayed asymptotic. It also gives 2π(2N)+O(N/log² N) jumps of absolute size greater than one (two +3 jumps per isolated prime), and only O(N/log² N) jumps of absolute size greater than three. No twin-prime conjecture is used.

## Transfer and limit

The bounded-composite witness, finite status memory, and reset are logically distinct. In the additive seam, Walsh and divisibility constraints similarly restrict a proposed local profile before a whole board is constructed, but there is no ordered greedy scan of all covectors and no prime-driven reset. Therefore the 8/11 constants cannot be substituted into the [64-row error bracket](https://github.com/eliottcassidy2000/math/commit/db68f9db4557750342b04680228fc9b781c9a524). The useful transfer is to retain the local **statuses and compatibility** instead of just the number of exceptions.

## Exact backlog, not just bounded displacement

At a cut after n steps, call an unused integer in [1,n] a live hole. The reachable-state certificate sharpens the width-eight bound to **at most four live holes at every cut**, globally, not just through a large prefix. In a reachable transition every integer below n−8 is already used, so count the zero occupancy bits for n−8 through n after emitting the new term. The maximum in the 4,826 states is four, and the exact prefix has four after n=6 (the missing integers are 3,4,5,6). The same cut also has four overshoots, by counting the n emitted labels. The replay additionally confirms that eight clean steps suffice to empty the backlog from every reachable occupancy state, even if prime statuses in that hypothetical clean run are ignored.
