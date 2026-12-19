# Exact longest-run counts for the 3–5–7 Chan–Pak wheel

The [sharp wheel window](https://github.com/eliottcassidy2000/math/blob/5f2e51814eb1ff06da8e32176fc2b08a3892dd7e/research/hardy-chan-pak-357-sharp-joint-avoidance-all-depths.md) gives the length. We determine its multiplicity at all mixed depths e3,e7≥4, e5≥4, with primitive reads (the common 49 and separate 3-parts removed).

Use the short periods T3=13·3^(e3−2), T5=31·5^(e5−1), T7=16·7^(e7−1). Then:
- If e5≥6, there are exactly **6,900** starts of three consecutive bad times in T3·T5·T7; a fourth bad time is impossible.
- If e5=4 or 5, there are exactly **92** starts of four consecutive bad times in that period; a fifth is impossible.

The count is of index classes, not absolute starts in a finite search range or prime attainment.

## Local multiplicities and the exact product

At three, the primitive II phase s=3 surviving mod 9 dies mod 27. Each of IP and PP has exactly one root mod 9 on the 13-step short period, at s=4 and s=13 respectively. In both cases the scalar-normalized 13-step return, divided by 9, has unit first variation mod 3. Thus each is a single simple branch on the short period at every higher depth. The resulting two classes cannot coincide because their base phases differ. See the [normalization and derivative setup](https://github.com/eliottcassidy2000/math/blob/f0def0dad4f8d9f7c5fa856759c3a8b14d28f55d/research/chan-pak-actual-skew-avoidance-all-primes-units.md).

At five, the [lift](https://github.com/eliottcassidy2000/math/blob/38841c881f220a1eb28ee7f03375330f9b54fe91/research/euler-chan-pak-uniform-return-five-adic-split.md) gives counts 15,5,5; the [pairwise lift check](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md) makes them disjoint at depth 4 and beyond, giving 25 classes in the union. At seven the [short scalar clock](https://github.com/eliottcassidy2000/math/blob/973c2e5dd249eabf443e0e1a827ecff9ae996473/research/chan-pak-tribonacci-split-scalar-shortest-seven-periods.md) gives 3,17,3, disjoint because no pair survives to level two, giving 23.

In the stable region the local supports each hit at most one of any four successive slots. Three bad slots must therefore assign the three primes bijectively. The CRT classes for different assignments are disjoint and each has 2·25·23 lifts, giving 3!·2·25·23=6,900. At the two crossover depths the only available local pair is the five-adic distance-three pair, occurring at one start, so it must cover slots 0 and 3. Assign the other primes to slots 1 and 2 in either order. This yields 2!·1·2·23=92.

More generally, for m coprime periods with root counts N_i and no local pair within a window of L slots, the number of starts where a given set of j≤L slots is all bad is
```
sum_{a=0}^j (−1)^a binom(j,a) product_i (T_i−a N_i).
```
To see it, for a fixed a-slot set, each local period omits those slots at T_i−aN_i starts, since the shifted root sets are disjoint. Apply CRT and inclusion–exclusion. For j=m this reduces to m! times the product of the N_i. This is a finite occupancy law, not independence of different slots.

Archive parallels: [guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) limits each register to one local use; [short-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keep the exceptional pair before combining intervals; [cross-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) distinguish composite occupancy from one bank's margins.
