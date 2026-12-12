# Three full-real arms can be pairwise free but jointly costly at conductor 19

In the finite cyclotomic heat model, attach full real fields of conductors coprime to the distinguished cubic of conductor 19, and to one another. A pairwise audit of the arms does not suffice. For conductors (13^a,17^b,31^c), with (a,b,c\ge1), every pair can be added at its standalone mass, yet adding all three has an exact positive surcharge:
```
mass = 2166 + 13^a + 17^b + 31^c + min(12·13^a, 16·17^b, 627).
```
Thus the surcharge is 156 if a=1, 272 if a≥2 and b=1, and 627 otherwise. The 31-arm is necessary for the three-way obstruction even though its conductor power does not influence the surcharge.

## Exact classification of minimal obstructions at zero surcharge

Use [the joint valuation optimizer](https://github.com/eliottcassidy2000/math/blob/c4d5632e3f10adb2f3d2b4b8914136ccd8d70a84/05-knowledge/results/heat_filter_prime_tower_joint_valuation_optimizer.md) and [the conductor-19 cubic table](https://github.com/eliottcassidy2000/math/blob/c815f39b39c5a0d19729a646b5082b4e77447368/05-knowledge/results/fermat_conductor19_prime_power_compositum_filter_switch_20261212.md). At the standalone optimum the cubic has normalized weight 38 and mass 19·3·38=2166. The three signed cosets have mandatory prime sets
```
A = {3,7,11,31},   B = {3,5,7,11,17},   C = {3,5,13,23,29}.
```
For a set S of distinct attached arm primes (none 19; only nontrivial arms), equality with the sum of standalone masses holds iff S misses at least one of A,B,C. The joint lower bound is the sum of the independent minima. Equality must realize one of the three cubic templates and leave every attached prime absent from the filter; conversely any missed template provides a realization with those standalone masses.

So the inclusion-minimal obstructions are precisely the minimal transversals:
- The singleton {3}.
- The pairs {x,y} for x in {7,11}, y in {5,13,23,29}, and the pair {31,5}.
- The triples {31,17,r} for r in {13,23,29}.

After discarding 3, choosing 7 or 11 hits A and B and needs any element of C. Without those choices, one must pick 31 for A, then either 5 for both B and C, or 17 for B and one remaining element of C. This proves completeness. In particular no new minimal obstruction first appears at four arms for this cubic. It is the number of *distinct least-mass supports*, not the number of available primes, that bounds minimal obstruction size in this test.

## Positive surcharge for the triple

Take the three primes {13,17,31}. The weight-38 templates meet this set respectively in exactly {31}, {17}, {13}, with exponent one in each case. In the joint formula an attached prime p of depth one multiplies its arm's cost by p. The three cheapest ways to keep the cubic at its minimum therefore have surcharges 30·31^c, 16·17^b, and 12·13^a. For a more expensive cubic, the first possible normalized weight is 49. It is attained using only powers of 7 in the first signed coset: use 49 copies of 1 for its class 1, seven copies of 7 for its class 7, and for class 11 use the single mark 49 (49≡11 mod 38). In other words the three sums are `49×1, 7×7, 49`, and their filter is 49. It avoids all three attached primes. Its surcharge is 19·3·(49−38)=627. Extra 19 depth cannot lower either branch (it multiplies the cubic mass and is unnecessary). This gives all alternatives, and 30·31^c≥930 never wins.

Here is an exact small check of the only cubic weights at most 49. The three signed cosets below are the existing cubic templates; the reachability loop allows repetitions.
```js
const cosets = [[1,7,11],[3,5,17],[9,13,15]];
function weights(banned) {
  return cosets.map(H => {
    const rows = H.map(t => {
      const ok = [true];
      for (let w=1; w<=49; ++w) {
        ok[w] = false;
        for (let u=1; u<=w; u+=2) {
          if ((u%38 === t || u%38 === 38-t) &&
              banned.every(p => u%p !== 0) && ok[w-u]) ok[w] = true;
        }
      }
      return ok;
    });
    return Array.from({length:49}, (_,j)=>j+1).filter(w=>rows.every(row=>row[w]));
  });
}
console.log(weights([]));          // [[38,49],[38],[38]]
console.log(weights([13,17,31]));  // [[49],[],[]]
```

This is higher-order compatibility in a finite shared-filter problem. It does not assert arithmetic gluing or a result about the absolute shtuka. The distinction from the conductor-89 switch is that here *all pairs* of the specified three external arms see zero surcharge.

## Tie-break by physical growing sites, not by lcm

Using [the physical growing-site objective](https://github.com/eliottcassidy2000/math/commit/6699c2a7798b53f86db07d5610032984109de820), minimize the sum of maximal prime powers of the filter among mass-optimal realizations. The sharp growing costs per replication round in the three regimes above are **99, 43, 45**, respectively. The full-real arms require no extra filter factor outside the winning cubic template. Projection preserves the filter, so the cubic lower bounds also apply to the original unsplit signatures.

In the first regime the only winning cubic template is C, with filter prime powers 9,25,13,23,29; in the second it is B, with 3,5,7,11,17. The mandatory primes and exponents follow from the unique two-mark decompositions in each nontrivial signed class at weight 38. In the last regime the cubic has weight 49 and must avoid all three attached primes. Only coset A allows weight 49. Its class 7 must be seven copies of 7: the only other allowed mark ≤49 is 45, which leaves 4. Its class 11 can be 49, or 27+11+11, with no other possibilities (solve 11x+27y=49 if 49 is absent). Class 1 may use all ones. The first choice costs 49 growing sites; the second costs 27+7+11=45. Thus the least numerical lcm 49 is not the least physical cost, even *at the exact same optimal visible mass*. These growing costs are conditional on first minimizing visible mass, not a full Pareto frontier.
