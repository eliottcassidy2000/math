# The optimal zero branch also recovers every sparse contact

This combines [Kaczynski's two/three-contact finite automaton](https://github.com/eliottcassidy2000/math/commit/08d2e491bcc57f3a86841ab5cc11308f26a85010), [Shannon's audited stride search](https://github.com/eliottcassidy2000/math/commit/cf16dd85bba6cbe3536ea9bb42ac6b1bd3d1744a), and [Fermat's noisy two-contact multiplicity](https://github.com/eliottcassidy2000/math/commit/57ac1e5f1f25e8ebee56741b8604ddb541e20ed9). The new link works at every fixed budget: a zero-detection bank is also the leading-order cost of full adaptive recovery. It also gives exact noisy schedules for budgets two and three for every fixed binary stencil.

Let the unknown contact tape c have at most b nonzero entries, with c=Gf mod z^n and G(0)=1 over F₂. A query is a raw read or a pair-XOR. Allow at most s false replies and e visible erasures. Define M_b(n,d) as the smallest multiset of queries such that each nonzero b-sparse contact tape changes at least d query answers from the zero tape. Multiplicity counts; a pair query changes its answer only when the two selected entries differ.

**General theorem.**
```
adaptive detection: M_b(n,s+1) + O_(s,e)(1)
adaptive recovery:  M_b(n,s+1) + O_(G,b,s,e)(log(n+2))
fixed detection:   M_b(n,2s+e+1) exactly
fixed recovery:    M_(2b)(n,2s+e+1) exactly.
```
Use at most n contacts when 2b>n. Fixed equalities follow by intersection of Hamming balls with erasures, and by splitting any at-most-2b difference into two contact tapes. The adaptive lower bound follows by running the algorithm on the honest zero tape: with only s distinguishing replies an alternative could stay on that same zero transcript. The converse is below. All statements use sparse contacts in the finite tape model, not prime sparsity.

## Replay one multicover rather than buying one scan per contact

Take a bank realizing M_b(n,s+1). Read it lazily in a fixed order, storing each non-erased answer. If the current estimate is a collection S of already discovered true contacts, subtract its *known entire* response from each cached answer. Thus the cache is a possibly corrupted transcript for the residual c−S, with exactly the old error locations.

Find any cached nonzero residual reply, reading further in the bank only if needed. Verify a candidate by majority of 2s+1 new non-erased replies to the actual underlying query, then correct that cache entry permanently. If the corrected residual reply is zero, it was one of the at most s wrong cache entries. Otherwise the read identifies a nonzero raw residual position (for a pair query, read one endpoint with majority to find which endpoint is nonzero). Recover **one** true residual contact from that position by stride bisection, described below. Add it to S. Recompute residual answers from the same cache, never restart the physical scan. The number of successful positive audits is at most b, and the number of false positive audits at most s.

When the physical bank is exhausted and no cached residual reply is positive, the residual is zero: otherwise at least s+1 true bank responses are nonzero, and at most s of them could have been hidden. Visible erasures simply cost one extra query each, across the entire algorithm. This proves recovery with one bank scan plus logarithmic localization cost per discovered contact. Detection needs no localization: the first verified nonzero is decisive, and the same zero argument handles exhaustion.

**Localization lemma.** Unless G is constant, choose T with G dividing 1+z^T (z is a unit modulo G). Put B=(1+z^T)/G, of degree <T. The causal impulse response is B times Σ_(j≥0) z^(jT), so after its start it repeats with period T. In a residual tape, a nonzero raw entry at index i is on a stride-T phase whose initial entry before index zero is zero. Binary search maintaining unequal endpoint values finds two neighboring stride points with different values; no monotonicity is required. All contacts at or before the earlier point contribute equally to both. Therefore the interval between the two points contains a true residual contact. Inspect at most T+deg G raw entries to find one by convolution, using verified reads with the known response subtracted. The search costs O_(G,s)(log(n+2)). For a constant G a nonzero raw entry already gives its contact.

## Budgets two and three: multicover is exactly half of raw multiplicity

For b=2 or 3, let A_(b,d)(N) be the least total raw mark multiplicity in N slots that hits each nonzero support of full contact weight ≤b at least d times. There is a rational optimal density ρ_(b,d), computed by a finite minimum-mean-cycle automaton, such that A_(b,d)(N)=ρ_(b,d) N+O_(G,b,d)(1). The state set from Kaczynski's pin automaton additionally remembers the cumulative multiplicity on raw ones, capped at d. At a site choose multiplicity 0,...,d with that cost. An accepting pattern leaves no nonzero witness with full contact weight at most b and multiplicity less than d. Use deg G terminal zero sites for the tail. The reachable-and-coaccessible minimum mean gives the lower slope; repeating its cycle between fixed entry and exit paths, and padding with fully guarded sites, gives the upper slope and bounded end error.

Each query in a distinguishing multiset touches at most two sites, so its endpoint multiplicities give the lower bound M_b(n,d)≥A_(b,d)(n)/2. For the converse, take two equal payloads with independent zero-pinned guards. Their full contact images never overlap, and every nonzero payload contributes at least two contacts because G does not divide a monomial. At budget at most three there is at most one active payload. Pair corresponding marked sites across the two payloads with exactly their chosen raw multiplicities. Each pair reads the raw value of the active payload. Replicate each guard pin d times so a bad guard itself already gives d differences. Thus
```
M_b(n,d) = ρ_(b,d) n/2 + O_(G,b,d)(1).
```
Consequently the adaptive recovery density at these budgets is ρ_(b,s+1)/2 and fixed detection is ρ_(b,2s+e+1)/2, for every fixed nonconstant binary stencil. Fixed recovery of two contacts instead requires the budget-four quantity M_4.

### An exact non-Pascal noise saving

For G=(1+z+z²)^3 the compact two-contact motif is {0,1,2,4,5,6}. The clean raw density is 1/5 from Kaczynski. For multiplicity d≥2, the exact raw density is d/6. The counting lower bound counts the six sites of each translate. Two-hit marks come from period three, one at every third site. Three-hit marks come from repeating 00001111: the second triple in the motif is the complement of the first after a shift of four. Every d≥2 is a nonnegative combination of two and three. Thus the adaptive pair rate with one lie is 1/6, smaller than the 1/5 obtained by just duplicating the optimal clean bank. At budget three, every compact witness contains a disjoint marked adjacent triple in the inverse representation, and one such triple is itself a witness, as in Kaczynski's calculation. Hence ρ_(3,d)=d/3.

**Exact replay.** Tested cached residual correction and stride localization on all at-most-three-contact tapes of length 11 for eleven different stencils (masks 3,5,7,9,11,13,15,17,19,27,31), with each possible location of a single false answer or no false answer in a twice-read raw bank: 58,696 transcripts and 155,848 successful contact removals. The replay uses exact Boolean arithmetic, with audits treated as verified reads. No assumption on how many actual prime contacts occur is made.
