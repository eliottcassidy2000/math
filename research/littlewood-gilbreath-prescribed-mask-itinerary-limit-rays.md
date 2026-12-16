# Every prescribed mask itinerary has its own sharp doubling ray

Fix the admissible width-eight prefix (50,10)^4, 210^8, (770,10)^4 and common filler/scale (10,40). Require an exact local first hit at every seam, so the next mark E is strictly greater than twice its predecessor. Let an arbitrary infinite word w prescribe which future blocks are alternating A(E)=(E,10)^4 and which are full F(E)=E^8. The mod-3-compatible marks satisfy E≡50 mod 120 for A and E≡90 mod 120 for F.

**Theorem.** For each w the finite limits D_j/2^j form a closed ray [λ(w),∞). The constants in the polynomial continuation bound can be chosen independently of w. If w,w′ share their masks through block j, then
```
|λ(w)−λ(w′)| ≤ C j^A / 2^j.
```
Every prescribed limit on the ray, including the endpoint, has a realization with unnormalized deficit L·2^j−D_j=O(j^A). In particular λ has an attained maximum on the space of mask words. Every L at or above that maximum has realizations with *every* mask itinerary, hence with uncountably many distinct gap tapes at the same normalized limit.

This concerns synthetic gap tapes and not actual consecutive primes.

## The only additional local check is at 7

Follow the [full-only continuation proof](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md), retaining one hole on each relevant wheel. At 2,3,5 the congruences above preserve the same omissions as in the starting prefix. At p≥11 each new address is affine in E with coefficient in {1,…,8}, nonzero modulo p. For a retained hole each address forbids one residue of E, so the eight new addresses cannot cover the wheel of candidate marks. This holds for both A and F and meets the same dimension-eight sieve criterion as the full-only construction. Restricting mod 7 first is harmless for these p.

For a full block take E=0 mod 7. For an alternating block write h for the retained hole minus the seam address modulo 7, so h is nonzero. If h≠4, take E≡4: the pair advance E+10 vanishes, and the block visits just offsets 0 and 4. If h=4, take E≡0: the four pairs visit offsets 0,3,6,2,5, avoiding 4. Thus every prescribed next mask has a legal residue mod 7. CRT combines it with the class mod 120. For each p≥11, the variable along this progression still has at most eight vetoed residues. The same lower-bound sieve with level z raised to a fixed sufficiently large power gives a legal mark in every interval of length H_j=O(j^A), with a width-eight constant independent of both prefix and prescribed mask. New primes are included through the new address count; they have a hole in the preceding shorter prefix.

The mod-7 check is replayable as follows:
```js
for(let h=1;h<7;h++){
 const d=h===4?0:4;
 let x=0;
 for(let i=0;i<8;i++){
  x=(x+(i%2?10:d))%7;
  if(x===h)throw Error(h);
 }
}
```

## Endpoints and dependence on the mask word

For a prescribed itinerary let M_j be the least mark at depth j. Its normalized value increases by strict doubling. Starting from any prefix, choose every next mark just above its doubling threshold using the uniform bound. The sum of the weighted extra costs converges, gives boundedness of M_j/2^j, and gives the tail bound C j^A/2^j uniformly. Extracting a nested chain from finite minimizers is legitimate because every fixed coordinate in those minimizers is bounded by λ(w) times its power of two. This proves attainment. On an endpoint-minimizing train the deficit satisfies
```
0 ≤ λ(w)·2^j−D_j ≤ λ(w)·2^j−M_j ≤ C j^A.
```
For L>λ(w) choose a long prefix of that train leaving enough room below L to reserve the weighted sum of future window lengths, as in the full-only proof. Pick each next mark just below the new reserved target. Its position stays within one window of the reserve, so its deficit stays polynomial and its normalized limit is L.

If two itineraries agree through j they have the same M_j. Both endpoints lie between M_j/2^j and (M_j+Cj^A)/2^j, giving the stated modulus of continuity. The binary-word space is compact and λ is continuous, so its maximum exists. Distinct mask words produce distinct gap tapes since every alternating block contains the unchanged filler 10 and every full block is constant with a strictly larger mark. This proves the common-ray multiplicity claim without assuming the endpoint is insensitive to the choice of masks.
