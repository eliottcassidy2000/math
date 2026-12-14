# Joint scalar–syndrome sumsets pay one rank factor, not two

The [XOR sparse sampler](https://github.com/eliottcassidy2000/math/blob/d9c9fb3430783510f27617c519975cb11a4d71/research/gilbreath_short_scalar_repairs_preserve_arbitrary_overlapping_binary_checks_20261214.md) preserved arbitrary overlapping binary comparisons but paid 4^r by conditioning two samples on zero syndrome. Keep the syndrome as part of the **same output** until the sumsets have been added. This reduces the exact-support repair bound to a factor 2^r, without any odd-group hypothesis or complement-rank assumption on individual colliding words.

## Joint sumset lemma

Let F be a finite abelian syndrome group with p∤|F|, p prime. Suppose each available block has a nonempty finite set B_j⊆F×F_p of simultaneous (syndrome, scalar) repair outcomes, and (0,0)∈B_j. Write m_j for the cardinality of its scalar projection. If
```
Σ_j (m_j−1) ≥ p |F|−1,
```
then their sumset contains every (0,z), z∈F_p.

Indeed let K be the stabilizer of the joint sumset. If K has a nonzero scalar projection, then it contains {0}×F_p: multiply an element with nonzero scalar by |F| so that its syndrome vanishes and the scalar remains a generator. Since the sumset contains zero, this proves the desired conclusion. Otherwise K projects trivially to the scalar clock, so |B_j+K|/|K|≥m_j for each block. By [Kneser's sumset theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=mat&option_lang=eng&paperid=182&wshow=paper),
```
|Σ_j B_j|/|K| ≥ 1 + Σ_j (|B_j+K|/|K|−1) ≥ p |F|.
```
If |K|>1 this exceeds the quotient space; if |K|=1 it forces the whole group, contradicting K trivial. Either way a trivial scalar stabilizer was impossible. The lemma is a sufficient condition from scalar projections, not an assertion that this numerical threshold is necessary for each fixed family.

## Use the unconditioned sparse blocks from the actual prime tape

In the [sparse prime-source repair theorem](https://github.com/eliottcassidy2000/math/blob/30f37c9adbc9d67d0f708cfddd52099362b97908/research/gilbreath_power_close_wall_sparse_flip_repairs_arbitrary_pins_20261214.md), take H=N^α, 17/30<α<1, and clock primes p∈[N−2H,N−H]. At almost every clock, after arbitrary fixed-fraction pins, there are N^α exp(−O_η(sqrt(log N))) disjoint superblocks whose scalar increment sets from sparse flips each have size at least
```
m = N^α exp(−O_η(sqrt(log N))).
```
The certificate holds for any starting sign board, even chosen with the pins after the clock is known; each listed outcome uses O(sqrt(log N)) unpinned flips. Only scalar weights and physical pin locations enter that certificate, not the check matrix.

For each block now label each sparse flip outcome by both its scalar increment and its actual increment in the **common** affine parity check (relative to the starting signs). Add the empty flip for (0,0) if needed. Let F=F₂^r for at most r arbitrary prescribed binary checks. No local syndrome is required to be zero. Group enough blocks so that their sum of m_j−1 reaches p·2^r−1; the joint lemma makes the final syndrome zero while attaining any specified scalar target. This costs
```
2^r N^(1−α) exp(O_η(sqrt(log N)))   physical flips,
```
and yields at least
```
2^(−r) N^(2α−1) exp(−O_η(sqrt(log N)))
```
disjoint repair groups when this packing count tends to infinity. In particular r≤β log₂N for any fixed β<2α−1 is allowed, up to twice the previous rank exponent budget. For example at H=N^(3/4), with r=floor((1/4) log₂ N), repairs cost N^(1/2+o(1)) rather than the obstruction encountered at the edge of the doubled-rank bound. There is no extra loss in the exceptional prime set: it is exactly the set from the unconditioned sparse support theorem. The starting board must already satisfy the pins and checks (or may first be put in the desired feasible affine class by at most r unpinned pivots).

The same argument allows check increments in any finite abelian group whose order is prime to the scalar clock, with |F| in place of 2^r. For instance a mix of binary and ternary ledger constraints can be retained together at every clock p>3. At a shared-prime clock a stabilizer could instead be diagonal, so projection alone would not imply the required pure scalar direction; this is the precise limitation of the coprime gluing step.

Archive transfers: [the phase-group partition hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/wheel-phase-group-rank-hierarchy.md) for keeping a marker until the final read, [the complement-rank ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/351175e512060c08091a6b1b04159150e821d039/cards/marked-ray-escape/gilbreath-parity-conditioned-rank-profile-bound.md) for seeing what local conditioning sacrifices, and [the integral multi-hole rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/multi-hole-wheel-rank-and-inverse.md) for a joint comparison at distinct prime clocks. This gives actual single frozen-board repairs, not independent prime-phase choices and not a constraint on the actual Gilbreath sign pattern.
