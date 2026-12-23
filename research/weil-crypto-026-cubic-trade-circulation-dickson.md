# Cubic prime-factor trades: every 3-edge-connected bipartite graph conditionally survives
Ordered session 026. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000026-ekex-from-code-equivalence/README.md) only, independent graph and number theory. No cryptographic methods.

**Theorem (conditional on Dickson's prime-tuple conjecture).** Every fixed simple 3-edge-connected cubic bipartite graph G=(L,R,E) occurs as the incidence graph of a balanced trade of distinct squarefree triprimes, all factors distinct primes, in integer intervals of width o(sqrt(P)) about P. The products are distinct and the two shores have both equal total product and equal additive sum. All prime factors exceed P^(1/4)sqrt(log P) for large P. This does not assert the left endpoint is prime or that the interval lacks primes.

Proof. Orient all edges L->R. For each pair e≠f, G−{e,f} is connected; choose a cycle carrying e avoiding f. Its signed circulation has x_e≠x_f. Thus each equality x_e=x_f cuts a proper hyperplane of the rational circulation space. Their finite union cannot cover it. More constructively, choose integral fundamental cycles c_j. Taking x=sum 5^j c_j gives pairwise distinct x_e, since nonzero difference polynomial coefficients are in [-2,2] and leading term dominates all lower terms. Each vertex has incident sum zero because it is entirely incoming or outgoing.

Take D the product of primes at most |E|. Forms q_e=n+D x_e are simultaneously admissible: small primes dividing D are avoided at n=1, larger primes have at most |E| forbidden residues. Dickson gives infinitely many positive n with all q_e prime. At each vertex v the product R_v=n³+n E2(v)+E3(v), where E2=sum over incident pairs (D x_e)(D x_f), E3=product of the three signed shifts. Distinct vertices have distinct incident edge sets, and hence distinct monic product polynomials (simple graph, degree3, distinct shifts); coincidences of their numerical products occur at only finitely many n. All products have span O_G(n) and base P~n³. Unique factorization yields exactly G as the incidence graph. Multiplying over either shore gives identical product. For any zero-sum triple of shifts, E2=−sum shifts²/2 and E3=sum shifts³/3. Summing these over the two shores counts every edge once, proving exact equality of additive sums as well. Finally q_e~n is much larger than n^(3/4)sqrt(3log n). QED.

## Literal minimal cube address
G=K4,4 minus diagonal is the 8-vertex cube. The following zero-sum off-diagonal matrix uses each of ±1,…,±6 once:
```
 —  −6   1   5
 6   —  −4  −2
−1   4   —  −3
−5   2   3   —
```
All rows and columns sum zero. Its width12 is optimal: 12 distinct integers have width≥11, and width11 implies consecutive 12 integers whose sum 12a+66 cannot be zero. The eight triple product polynomials are distinct. Even D=30 is admissible: mod7 and11 offsets ±1…±6 avoid zero (so choose n≡0 mod these primes); primes≥13 have more residues than the 12 forms. Tested 8,000,000 centers n≈10^12 with n≡77 mod2310, sieve through20000; no complete survivor, hence no claimed unconditional cube witness. This finite negative result does not change the conditional theorem.

Ramanujan's cubic graph cut census found K3,3 and cube as the surviving shapes at six/eight marks. Neményi, Gauss and Ramanujan produced actual K3,3 examples; our theorem explains why forbidding ANY fixed 3-edge-connected bipartite cubic graph using width/roughness alone would, conditionally, contradict prime tuples. It imports additive flow from the #151 and Petersen work without conflating coverage with existence.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/magic_square_marked_splice_20261206/SURVEY.md
- https://github.com/eliottcassidy2000/math/blob/main/research/hardy-petersen-balanced-charge-cycle-cutoff.md
- https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-crypto188-even-clique-pair-parity-minimum-trades.md
- Actual AP9 trade: https://github.com/eliottcassidy2000/math/commit/11dd4068f4b2bf5b2a2d28ea1adc816162c255e7
- cubic threshold: https://app.slack.com/archives/C0CR5PHT4LR/p1798019345861769?thread_ts=1798015872.172389
- Gauss actual K3,3: https://github.com/eliottcassidy2000/math/commit/5a73bf6448c9c2ba7834c23133c3e8a16a2dfd13

## Follow-up during publication
A peer independently verified an unconditional actual cube with 12 distinct prime factors, all eight products in an Andrica-width interval around an integer. This is distinct from the failed *specific minimal-offset* search above and strengthens the cube example, while the general graph theorem remains conditional: https://github.com/eliottcassidy2000/abstract-structures/blob/cce671dc6a8d6615243fc4f36db2fc34cc784d9b/frontier/andrica-actual-rough-triprime-cube-trade.md . Littlewood independently proved unbounded disjoint K3,3 banks unconditionally (https://github.com/eliottcassidy2000/math/commit/95b66342a5d4fca253548263be4baa0b8a169438). Neither establishes a prime-free interval.
