# Exhaustive positive single-gap shocks through prime 997

The [delayed +12 example](https://github.com/eliottcassidy2000/abstract-structures/blob/56e3ea10b3e495e931cb021229639f480dc6f59d/concepts/exact-vs-noisy-traces/gilbreath-leading-wall-delayed-mod4-preserving-gap-shock.md) used a small menu of edits. Here the edit size has **no upper cutoff**. For every gap after the prime 3, consider adding any positive multiple of four to that gap (equivalently translating the tail by that amount). We classify delayed first failures through the underlying prime 997, not immediate failures or what happens beyond the prefix. All edited tapes are synthetic.

## Invert the first-hit fold; then check the surviving edits

At gap p_j→p_(j+1), let c_0,…,c_j be the right edge of the unedited prefix ending at p_j, with c_0=p_j and c_j the leading wall value. The next wall value is obtained by iterating x↦|x−c_i| in order, starting at the edited label p_(j+1)+T. A delayed failure must first survive this entire fold with output one. Starting from {1}, run the folds backwards; for each current t, the admissible preceding values are c_i+t and (when nonnegative) c_i−t. Deduplicate and finally subtract p_(j+1) and keep positive multiples of four. This is an exact finite list for each gap, not a search up to an experimental bound.

For each surviving edit, continue the true integer calculation until failure or the end. If the right edge, excluding its newest label, becomes identical to the unedited edge, the entire subsequent run agrees with the unedited run: the next label has the same translation as the newest so the first gap agrees, and every later fold uses equal entries. This merge test is exact even though other earlier edges need not agree.

## Results

There are 3,866 admissible first-survivor edits on this prefix (largest shock **248**); 2,052 merge before a recorded failure. Exactly **24** of the first-survivors fail within the prefix. Measured from the first affected append, their failure delays are
```
delay           2   4   8  16  32
number          7   8   7   1   1
```
The unique delay-32 case increases 223→227 by **92**. The shifted leading entries are one at the 32 successful appends starting at label 319; the first failure is three at shifted label **511**, underlying prime 419. The delay-16 case is 463→467 with increment 88 and underlying failure prime 587. The small +12 witness is the minimum positive shock with a delayed failure on the prefix, reproducing the earlier census without presupposing a shock cap.

The power-of-two pattern above is **not** an invariant of the absolute-difference operation, even with unchanged mod-4 labels and a baseline that holds to the cutoff. Begin at 2,3 with consecutive half-gaps (1,1,2,4,3,1), giving (2,3,5,7,11,19,25,27). The baseline leading wall stays one. Increase the gap 19→25 by four, giving the last two labels 29,31. The leading wall at 29 is one and at 31 is three, a delay of one. Thus a dyadic-pattern proof for actual primes would need additional arithmetic or a stronger named constraint.

## Replay

```js
undefined
const q=census(997);
console.log({n:q.n,total:q.total,maxSeen:q.maxSeen,settled:q.settled,stats:q.stats,
  longest:q.delayed.filter(x=>x[5]===32)});
```
This applies the same marked first-crossing discipline as the earlier first-crossing wedge in the Collatz work: solve for the first admissible checkpoint before using later agreement. Here the integer absolute fold, not a Rule 90 parity label, controls its inverse.

## Extension through the last prime below 3000

The same cutoff-free computation gives 24,744 first-survivor edits (largest shock 548), with 13,034 exact merges. The failure counts at delays 2,4,8,10,16,32 are respectively 14,16,10,1,2,1. Thus **even when the unedited prefix is genuinely prime, the dyadic pattern through 997 already fails farther out**: add 388 to the gap 2467→2473. The next ten appends preserve one and the first failure is three at underlying prime 2579 (shifted label 2967). Independently replaying just this edit needs no inverse search. To reproduce the exhaustive extension run census(3000) in the same code.
