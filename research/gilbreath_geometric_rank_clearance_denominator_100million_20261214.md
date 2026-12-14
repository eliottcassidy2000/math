# Geometric eligibility versus actual one-short heat: the exact high-rank denominator

[Shannon's 100-million sparse Lucas replay](https://github.com/eliottcassidy2000/math/blob/de5bf637a2915844032184574e163e302fba4820/research/gilbreath_sparse_lucas_binary_tail_actual_hot_census_100million_20261214.md) tallies the marked hot addresses. Invert the computation: before reading the fold, enumerate **every odd composite that geometrically could evade a full 1,000-rank bank** in the same range. Then read only the relevant folds.

## The candidate reduction does not inspect the triangle

If n lies strictly between p_i and p_(i+1), and q is its least prime factor, put l=the first prime index strictly above n−2q and r=the last strictly below n+2q. The clearance in the complete-outgoing-gap convention is K=min(i−l,r−i−1). If K≥k, the left open interval contains at least k+1 primes. Let D_k be the minimum span of k+1 consecutive primes up to the launch cutoff. Then 2q>D_k. In particular if (floor(D_k/2)+1)^3 exceeds the maximal label, every such candidate is a semiprime, including the square case. This necessary condition uses only order and physical separation, before looking at any comparison sign.

For a fully elementary uniform counterpart, a candidate n with at least j prime factors counted with multiplicity has q≤n^(1/j). Each length-2q interval contains at most 8 ceil(2q/30)+3 primes by the mod-30 wheel (with the exceptional small primes counted separately). Thus large clearance in a short physical interval eventually forces low multiplicative length. The exact finite prime-span certificate is much sharper than this uniform wheel estimate.

## Finite denominator and two distinct records

Allow all launch primes p_i≤100,000,000, hence all trial labels through 100,000,005 before the first prime past that cutoff. The minimum span of 1,001 consecutive primes through the cutoff is 7,925, from 2 to 7,927. Therefore q≥3,963 and q³ exceeds the largest label. Enumerate semiprime products p·q' with p≥3,963 and q'≥p; exactly 615,656 products fall in the range. Binary search determines l,i,r as above.

The exact geometric denominator at K≥1,000 is **6,716**, of which 88 are prime squares. Shannon's certified maximum exact prefix length 174 suffices to recompute each requested edge independently from just its last 176 input half-gaps, retaining the last value >1 as cutoff. These 6,716 sites use 6,648 distinct edges. With Shannon's one-short criterion (trial height≥R, actual successor height<R), **906** are hot, of which **10** are squares. Of the remaining sites, the successor itself fails the counterfactual one-short test in 1,736, while the named candidate is already paid in the other 4,074. These are exact conditional finite counts, not densities of actual primes or success claims at all depths.

| Minimum K | Geometric candidates | One-short hot | Squares | Hot squares |
|---:|---:|---:|---:|---:|
| 1000 | 6716 | 906 | 88 | 10 |
| 1025 | 2982 | 394 | 52 | 8 |
| 1050 | 900 | 114 | 29 | 4 |
| 1075 | 114 | 12 | 6 | 1 |
| 1094 | 17 | 3 | 2 | 1 |
| 1100 | 8 | 1 | 0 | 0 |
| 1109 | 4 | 1 | 0 | 0 |

The geometric maximum is **1,122** at 99,610,757=9883·10079, but that trial arrives at height **0**, not 2; its actual successor arrives at 1. The second geometric maximum, 1,117 at 99,608,261=9871·10091, is also already paid (height 0). Therefore geometry alone would overstate the selected maximum 1,109. The square maximum 1,094 is attained by *two* geometric squares: 9941² is hot and 9967² is paid. For the former cutoff R=2, the trial arrives at 2 and the successor at 0; for the latter the trial arrives at 0 and the successor at 1. This is an actual record-level mark distinction after the prime environment is known, not merely a proxy mask.

## Minimal replay

Sieve primes through 100,025,050. Let upper(v) be the first prime index with prime >v, using primes indexed from 2. Set E=upper(10^8), maxLabel=prime[E]−2. Compute min(prime[j+1000]−prime[j]) over j+1000<E. Enumerate unordered prime pairs 3963≤p≤q with pq≤maxLabel. For each n=pq use
```
 i=upper(n)−1
 K=min(i−upper(n−2p), upper(n+2p−1)−i−2).
```
When K≥1000, take the last min(176,i−1) half-gaps ending at prime[i]. Repeated absolute adjacent difference gives the exact right-edge suffix in that cone; retain only the prefix through its last entry >1 (the referenced full-history replay certifies its length ≤174 for every requested launch). Fold both a=(n−prime[i])/2 and g=(prime[i+1]−prime[i])/2 through that integral prefix, and iterate R←max(d,R−d) on the same drivers. The two comparisons recover precisely the marked census. The proof of rank eligibility is independent of Shannon's full-history cutoff, and the reversal from geometric candidates to the exact fold counts is a separate finite audit.

A next arithmetic target is to compare how often the **same** geometric corridor allows different one-short marks within a single controlled residue class, not to infer hot selection from the extremal factor histogram alone. Nothing here proves a large-rank upper bound for all hot sites.
