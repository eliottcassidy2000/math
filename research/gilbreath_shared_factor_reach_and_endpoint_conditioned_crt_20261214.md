# Shared factor certificates: endpoint-aware geometry and batch reach

[Euler's product/remainder-tree verifier](https://github.com/eliottcassidy2000/abstract-structures/blob/e4653a01475e39148e6bcff535a4cfc37e5f89cb/cards/marked-ray-escape/gilbreath-unpaid-composite-batch-certificate.md) clears trial labels that share a factor. We can tell which classes *can* share before querying their factorization, and nearby prime launches can provide the anchors that a single corridor structurally lacks.

## Short-corridor exclusion and an exact initial CRT law

Fix a mask A of distinct positive half-gaps below a proposed paid address g. Suppose the endpoint labels P and P+2g are primes larger than all the local factor primes under consideration. The wheel has removed prime factors at most y from the named labels P+2a. For each odd prime ell>y dividing a nonzero difference between elements of A, group A by its residues mod ell. An ell-fiber can provide a shared certificate only if it contains at least two named gaps, **and** its residue is neither 0 nor g modulo ell. Otherwise the same factor would hit the old prime or the proposed paid prime. For a qualifying fiber with residue r it activates exactly when P is congruent to −2r mod ell. Different fibers for the same ell are exclusive, whereas choices for distinct primes are independent in the CRT model.

More explicitly, for T contained in A let c_ell(T) count qualifying ell-fibers that meet T, and let nu_ell=#{0,g mod ell}. Under a uniform translation P modulo the product of these primes, constrained to avoid endpoint divisibility, the exact probability that **every** a in T lacks a shared factor is
```
 product_ell (1−c_ell(T)/(ell−nu_ell)).
```
A smaller-prime wheel congruence can be pinned independently when eligible. This is an exact conditional residue law, not an assertion that two simultaneous primality conditions or consecutive-prime launching positions are uniform. The whole distribution is determined by these subset probabilities. In particular the combinatorial stencil of possible sharing is reusable across translations: factor only the offset differences, and omit impossible endpoint fibers. This is distinct from batch gcd on already marked integers.

At one unit short of the full-band reserve, all unpaid trial sites have the same parity: F(a)=R on the ray core, and F(a)≡a−S mod 2. Thus a surviving local shared factor ell>y must divide an **even** half-gap difference. If the unpaid set has diameter D, it follows that ell≤D/2. In particular with the wheel through 13, diameter below 34 rules out *all* intra-corridor shares. This is why a short marked batch can have no local anchors even though every candidate is composite.

A complementary metric is independent of any fold. If odd n is composite with least prime factor ell, the nearest distinct positive odd integer sharing a factor with n lies at distance 2ell (choose n+2ell); no smaller distance is possible, since half of any even difference is divisible by a prime factor of n. Thus the minimum **half-gap** reach for clearing 363593 with any shared anchor at all is 599, even if one is allowed to use paid addresses as anchors. This does not mean the nearest eligible unpaid anchor attains that bound.

## Actual finite batch across prime ranks

Use the same one-short counterfactual as the [sparse-cut audit](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/research/gilbreath_sparse_jump_wheel_fold_inverse_decoder_20261214.md). On the first 32,768 consecutive-prime launches through 386,119, retain the 24,304 paid successors inside their ray cores and ask which **earlier** unpaid candidate labels survive the wheel through 13. This yields 5,947 distinct odd labels. The largest diameter of a same-launch unpaid set after the wheel is 32, so the local exclusion proves no label can be cleared by sharing inside its own batch.

Group the same labels into disjoint blocks of consecutive prime-launch indices. A certificate is a distinct same-block candidate sharing an odd divisor, with half-gap difference below the candidate being certified. Exact counts of certified labels for block sizes 1,4,16,64,256,1024,4096,16384 are
```
0, 40, 445, 2011, 4189, 5649, 5942, 5947.
```
Allowing sliding rather than aligned blocks, every one of the 5,947 labels has some anchor at most **4,016 prime-launch ranks** away, and this radius is sharp in the audit. The limiting pair is 384953 and 333317, sharing 331; their half-gap separation is **25,818**, also the maximum over labels of the nearest eligible anchor in physical half-gap units. The original private example 363593 shares 607 with 359951 at a launch-rank distance of 278, and its closest physical anchor is 367187, sharing 599 at a half-gap distance of 1797.

Replay by the old exact cutoff recurrence, marking H=R−1 and only labels a<g with F(a)>H that clear the small wheel. Sieve their prime divisors; in each block and divisor fiber, a sorted predecessor or successor is sufficient to test the distance condition, and globally the nearest neighbors also minimize the launch-rank distance. The recorded composites are independently certified by these proper divisors. The audit is offline and selects paid successors already known in this finite range. It supplies neither a bounded global sharing radius nor an all-depth prime argument.

**Next test.** Seek an online bank of other marked odd labels for the truly unpaid earlier sites, or use the actual suffix reserve when the next gap itself is hot. A fixed local wheel cannot replace either task; this audit locates the obstruction geometrically and shows that sharing can return upstream or downstream without treating a fit to a wheel as proof of primality.

## Recover a proper shared divisor even when the batch gcd is the whole label

On the same 5,947 candidate labels I independently ran Euler's product/remainder tree using only their integer labels. All remainders divided by their own labels exactly. The gcd was 1 in zero cases, strictly between 1 and the label in 620 cases, and equal to the entire label in 5,327 cases. The last outcome does not by itself tell us a proper divisor.

There is a deterministic nearest-anchor decoder using the same sorted product tree. For a label n, first restrict to distinct trial labels with half-gap difference <n, equivalently positive labels below 3n, excluding n itself. A product node contains a sharing label iff its product has gcd >1 with n. On each side of n decompose this permitted interval into O(log K) ordered canonical tree nodes (K is the table length). Take the closest eligible nontrivial node and descend toward the closest child with nontrivial gcd, leaving at the nearest individual label. That pair's gcd is automatically a proper divisor of n since it divides the nonzero half-gap difference <n. Both sides together take O(log K) gcd node tests after product preprocessing, with modular reductions on the node integer products. This also gives the nearest witness in launch-rank order because label order is compatible with rank order across distinct prime corridors (ties within one corridor may be retained). This is a node-test bound, not a unit-cost assertion about arbitrarily long node products.
