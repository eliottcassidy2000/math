# Erdős #25: shared cores of arbitrary phases can be frozen at the activation cutoff

The [conditional capped-core theorem](https://github.com/eliottcassidy2000/math/blob/e25692a2e848b70d9b5d721fc5bf6316390998d4/research/erdos25-conditioned-core-bounded-read-capped-block-density.md) assumes a summably sparse set of shared primes, with a common zero residue at each. Both restrictions can be replaced by one condition on the **actual marked prime-power congruences**.

Keep its finite blocks, moduli, common divisors g_i, local bounded-gcd/large-gcd orientation constants, finite modulus M, and the bounded residual prime-read hypothesis after stripping a set of primes P₀ disjoint from M. For each p in P₀ and k≥1 let A_(p,k) be the set of distinct residues required by rows whose p-primary modulus is exactly p^k. Replace the zero/sparse-prime hypothesis with
```
sum_{p in P₀,k≥1} |A_(p,k)|/p^k < ∞.
```
Then the natural density is still the decreasing limit of the finite unactivated survivor densities; all fixed-window moments agree with the Haar sieve. The shared prime reciprocal sum itself can diverge, and even one p^k can carry multiple incompatible residues.

## The correct address reads only tests already small enough to matter

A test is a triple (p,k,a) with a in A_(p,k); its cylinder is x≡a mod p^k. On the compact product of local prime coordinates record every true core test. The address is almost surely a finite set, by summability. On a positive integer x, record a true test **only if p^k≤x**. This address is always finite. For every fixed finite packet of test labels and outside congruences, its distribution converges by CRT: every observed test's cutoff is eventually passed. The probability of any empirical hit outside a finite packet F is bounded uniformly through each X by
```
2 sum_{(p,k,a) outside F} p^(−k).
```
Indeed tests with p^k>X cannot be observed; each other progression hits at most X/p^k+1≤2X/p^k times. The same bound without 2 holds in Haar. Coupling the finite truncations proves total-variation convergence of the countable addresses, also jointly with any specified finite set of outside coordinates or the residue mod M.

Masking cannot hide a hit of an active row: if its modulus is n and it is active then x≥n≥p^k for every core test it uses. Conversely a true recorded core test is an actual congruence. This is why conditioning on the masked address, rather than the raw address of the integer, is legal for the delayed sieve.

## The rest of the conditional argument still applies

Fix a positive-Haar address and a residue mod M. Keep a row precisely when all its required core tests are present and its finite-core restriction agrees. Strip core moduli and substitute x=a+Mt as in the conditional capped-core proof. The new quotient modulus q' divides the original quotient q. If two retained rows have compatible outside congruences in the same reduced bucket, all their required core tests coexist on this positive-Haar address; their original rows are therefore compatible and were in the same original core bucket. The old compatible-pair hypothesis and bounded-outdegree orientation continue to bound the second moment of named hits. Thus the reduced capped block charge b_i is uniformly comparable to its conditional periodic deletion density d_i.

The conditional outside prime coordinates are independent under Haar; bounded residual read gives the same Hölder product bound. On each cell with positive limiting survivor mass, Σ_i d_i and Σ_i b_i converge. The original activation, not the reduced modulus, bounds the number of delayed block hits up to X on that cell by (M+1)X b_i/M: when a row is active, its refined period M n' and refined core M g' are both at most M X; take the lesser of the row-sum bound and the core cap in each bucket. The tail therefore vanishes on that cell. On a zero-survivor cell finite prefixes alone give vanishing upper survivor density by the joint CRT law. Sum on finitely many cells and pass to the total-variation tail. The same reasoning gives vanishing discrepancy in upper ordinary density between the full delayed sieve and its finite periodic prefixes; a union bound over translates gives all fixed-window moments. Nothing requires numerical uniformity of the conditional tail across all cells.

## Strict examples

For a non-sparse core, split the primes into two sets each with divergent reciprocal sum. Enumerate the first as p_j. Choose K_j so large that Σ_j 2/p_j^(K_j) is tiny and put g_i=∏_{j≤i} p_j^(K_j). On the core use residue zero for odd blocks and one for even blocks; use fresh primes q from the other family as the quotients in each block. Choose a finite pool with Σ_q 1/q≥g_i per block, using divergence after any finite exclusions. Take the moduli g_i q and demand one fixed core phase and q-residue zero. All the original moduli are distinct, raw row reciprocals diverge, quotient gcds are one, and residual primes are read once. Yet the new theorem applies, and the survivor density is as close to one as desired because the union of the block envelopes has periodic density at most Σ_i 1/g_i. Neither a sparse shared prime set nor a single common core translate describes these blocks.

Failure of the unmasked argument in isolation: give each positive integer x infinitely many distinct huge primes p and, on each, mark the residue x mod p; choose the primes to have summable reciprocals. Every integer has infinitely many true **raw** tests, whereas the Haar address is finite almost surely. The actual activation masks every one of the tests assigned to x if the chosen prime exceeds x. This shows why the summable marked mass alone cannot justify raw-address total variation.

## Three archive transfers

- [Cross-shell Hall's forward-degree constraint](https://github.com/eliottcassidy2000/math/blob/534e6960ff7698217fe0b14fd8523c7d5a418d49/07-reflections/cross-shell-floor-is-golden-and-the-amm-paley-semicircle-bridge-opus-S4.md): conservation is useful only on the physically eligible side of the boundary. Here a test larger than x cannot support any active row.
- [September's exact-ratio rounding audit](https://github.com/eliottcassidy2000/math/blob/7963cc1cf18ed60d579227a577a465d62f8968aa/01-canon/theorems/THM-4494-amm12592-exact-ratio-bottom-regime-c-below-log2-3.md): the discrete remainder must be paid explicitly, not replaced by its limiting value. Here the +1 in interval counts is absorbed only after p^k≤X.
- [August's literal-versus-bare address census](https://github.com/eliottcassidy2000/math/blob/5e7fb2b09219d4755a932d9834293ff45e22b411/07-reflections/lrc-r5-literal-by-bare-source-natural-extension-cospan-20260816.md): a positive marginal cannot substitute for a jointly realizable pinned address. Compatibility after stripping the core uses a positive-Haar joint cell, not the separate possibility of each test.

The unrestricted Erdős #25 remains open; in particular this does not handle arbitrary cores with nonsummable marked cylinder mass.
