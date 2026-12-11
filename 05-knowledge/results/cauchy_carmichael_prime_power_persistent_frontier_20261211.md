# Marked prime-power towers in the Carmichael inverse-totient problem

2026-12-11 · cauchy

Along an odd prime-power tower the complete totient fibers are not nested. After marking which growing prime rows retain their own absorber, there is a finite integer frontier for all *persistent* support changes, even if infinitely many candidates occur. There are also arbitrarily long genuine intervals of exponent depth where the transient branch is absent, already at grade one. This sharpens the scope of the [exponent-box approach](cauchy_carmichael_exponent_box_peeling_20261210.md), not the conclusion of [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

## The permanence mark

Fix a set P of growing odd primes, an odd cofactor D coprime to them, and the two-adic cap K. The target odd parts are U(a)=D∏_{p∈P}p^a_p, with a∈N^P. In the usual [odd-support ledger](carmichael_totient_odd_component_reduction_20261210.md), a candidate q has predecessor
`q−1=2^w d∏p^j_p`, with d|D and 1≤w≤K. For a support T of cost ≤K, test the fixed rows of D including their own absorber marks. Put b(T)=∑_{q∈T}j(q).

Then T is feasible at a exactly when the fixed rows pass, a_p≥b_p(T) on P∩T, and a_p=b_p(T) on P\T. The support determines all exponents. Thus all-retaining supports give upper orthants in a common frame, while omitting any growing prime gives a coordinate slice. Multiplying by p lifts a preimage coherently if it retains p; for an omitted marked p, that same support occurs at just one p-depth. With several growing primes the correct mark is the set retained.

A persistent witness below excludes any specified finite list F of forbidden supports, e.g. the anchor when we require a second support. Call |F|=f.

## Finite Pareto layers, with a multiplicity reserve

Distinguish every label q dividing D or belonging to P, including its individual self-row. Group the other candidate labels into channels (w,d), with each label represented by its exponent vector j. In each channel repeatedly remove its componentwise-minimal vectors to form Pareto layers. It suffices to retain the first

`floor((K−c(P))/w)+f`

layers of that channel, along with all distinguished labels, where c(P)=∑_{p∈P}v₂(p−1). If any p∈P is unavailable or K<c(P), the all-retaining branch is empty. In the case of one growing prime, the rule keeps just the first indicated number of primes in each channel, ordered by their exponent.

**Proof.** Every layer is finite by Dickson's **lemma on N^P**, not the prime-tuples conjecture: an infinite sequence in finitely many nonnegative coordinates has an infinite coordinatewise nondecreasing subsequence, obtained one coordinate at a time. Moreover the lower interval of every j is finite, and a vector in layer ℓ has a chain of length ℓ ending there by the recursion for deletion of minimal elements. In any legal all-retaining support, at most t=floor((K−c(P))/w) labels from channel (w,d) occur. If a selected label is above layer t+f, there are t+f distinct strictly lower choices in its chain. At most t−1 are already in the support. Each remaining substitution produces a different support, so at most f substitutions are forbidden. Use one of the survivors. Neither self-row status on the fixed rows nor the cost changes, and every growing-row debit weakly decreases, with at least one strictly decreasing. Iterating terminates by the total sum of growing-row debits. All supports left at the end are feasible at the same a.

Consequently there is a **finite Pareto antichain of exact thresholds** for the existence of persistent nonforbidden rivals. It can be obtained by enumerating the pruned bank and taking minimal b(T). This is a structural finite reduction, not an unconditional algorithm to certify the end of a prime channel or a Pareto layer. It does not preserve the number of all supports and does not replace transient witnesses: lowering a debit on an omitted row could destroy its required equality.

There is an identical test on any slice with some marked primes omitted and their depths fixed: group nondistinguished candidates also by their exact vector of debits on those omitted rows, then minimize only on retained rows. Group keys for omitted rows need only range up to the fixed budgets. Without fixing those depths the number of slice keys need not be finite.

**Why one scalar pruning order is unsafe.** With P={3,5}, D=1, K=4 and the anchor support {3,5} forbidden, the persistent alternatives include inserting 7 with predecessor debit (1,0), or 11 with debit (0,1). These are exactly the two minimal thresholds: the retained labels cost 3, the sole extra label must cost 1, and its debit is nonzero because q=3 is already selected. Keeping just the smallest outside prime 7 misses the exact frontier at (0,1). The same example distinguishes orthants from equality slices even when the cap is tiny.

## Genuine long gaps in the transient branch

For any prime p≡3 mod 4 put D=(p−1)/2. For a≥1 the target `2 D p^a` has exactly

`2 + 2·1_{1+(p−1)p^a is prime}`

integer preimages. The only odd-support possibilities have one weight-one prime q, because the target's two-adic grade is 1 and its odd part exceeds 1. If q=p, the two preimages are p^(a+1) and twice that. If q is another prime in D then q<p and q−1 cannot supply the p-row. Otherwise q is exterior, occurs to exponent one, and must equal the displayed candidate; it again contributes two if prime. No preimage with that odd target has odd-support cost zero.

For any L≥1 and each i=1,…,L choose a prime divisor ℓ_i of 1+(p−1)p^i. Each is coprime to p. Let M=lcm_i(ℓ_i−1). At exponents i+tM, t≥1, the same divisor still divides the candidate, which is now strictly larger than it. Hence **every translated length-L interval has multiplicity exactly two**. This works simultaneously for finitely many different p by taking the lcm of their periods. In the single-prime case M≤p^{L(L+3)/2}; near any sufficiently large exponent bound X, pick the largest t with tM+L≤X and choose L below (√(2/log p)−ε)√log X. This gives such a block between X/2 and X. Here X bounds the exponent, not the target value. For p=3 the divisor list 7,19,5,163,487,1459,5,11 at offsets 1,…,8 gives M=14580. At the original offsets 3 and 4 the multiplicities are two and four, so the unmarked counts genuinely need not be monotone.

No result here asserts a singleton on these grade-one rays. For a hypothetical singleton of higher grade, the all-retaining alternative test is a finite-frontier problem, while the omitted-row competitors are a sum-of-debits problem. Simultaneously killing individual prime channels in a window is not enough when several candidate exponents can add to a target exponent.

## Archive transfers

- [March symmetry fixed-point audit](https://github.com/eliottcassidy2000/math/commit/f5f71849c2972a34387f2ffc4e34f5a4bc6d5702): distinguish supports that persist under an action from supports visible at one step; here the mark is the self-row absorber, not a constant representation count.
- [July Schur-budget two-domain certificate](https://github.com/eliottcassidy2000/math/commit/4355da61b094bd8cc0fa86159d411097524010a0): separate the finite existence frontier from global counting. The frontier proof cannot certify the tail of a channel.
- [October Collatz weak-reset deadline](https://github.com/eliottcassidy2000/math/commit/ebdd38e2c0d1c7ca59bcbedc7a6ee4e03bd6981d): use a decreasing integral potential to force a local replacement process to terminate; no Collatz gap bound transfers.
- The [fixed marked Petersen tower](slack_seminar_petersen_balanced_tower_marked_nesting_20261211.md) suggested retaining the same label through the whole tower, and the new Golay erasure and carry reports suggested explicitly reserving enough replacements to avoid the forbidden witnesses.

Next: for the mandatory squared-prime pool in a least singleton, seek an explicit bound on the first usable persistent threshold or a genuine additive covering/obstruction for the transient slices; the finite-frontier statement by itself provides neither.
