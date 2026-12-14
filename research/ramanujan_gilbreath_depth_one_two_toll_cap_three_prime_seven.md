# Seven is the unique single odd-prime obstruction for long cap-three depth-one tolls

Normalize the inside half-gaps of a maximal residue run by its modulus m, writing x=(x₀,…,x_(n−1)). Consider the joint toll pattern that spends one unit on each boundary at depth zero, one at depth one, and zero thereafter. The last nonzero inside row is constant by the [bilateral toll identity](https://github.com/eliottcassidy2000/math/blob/cadbe7c89a2dcadb12f4a39ca6be99e4f1a83253/research/gilbreath_bilateral_toll_last_mark_20261214.md). Thus exactly this pattern is characterized by endpoints x₀=x_(n−1)=1 and |x_(i+1)−x_i|=1 for every i. The [triangular tent](ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md) shows that without a cap this pattern passes all local prime tests for arbitrarily large n.

**New cutoff with cap three.** If max x≤3, 7 does not divide m, and the named primes of the run are all above 7, then n≤11. The cutoff 11 is sharp for the modulus-seven test. It is sharp for *actual* consecutive primes conditional on Dickson (including the two exterior slots). Among single odd primes not dividing m, **7 is the only one that bounds n** in the cap-three model. Over 7 cap four restores arbitrarily long modeled runs. These statements require the common second toll at depth one; they do not assert a cutoff for any other depth or for the prime wall.

## The two-hop guard

The word has odd length n=2h+1. Alternating parity forces every second gap to be 2, and all the others are 1 or 3. Let s be the current normalized prime position modulo an unused odd prime p: raw prime values are normalized by dividing by 2m modulo p. A two-gap step is either (1,2) or (3,2), thus increment 3 or 5. Its arrival s' must avoid {0,2}: the final prime sits at s', the intermediate at s'−2. The initial prime needs only to avoid zero, the first step must be 3 because x₀=1, and the final single gap 1 requires the last paired state not to be −1.

For p=7 the guarded states are {1,3,4,5,6}. Its arrows are
```
5→1,3 ; 3→1,6 ; 1→4,6 ; 6→4 ; 4→nothing.
```
After the first pair the remaining path has at most four arrows, since the graph is acyclic with longest path 5→3→1→6→4. Five pairs plus the final gap give n≤11. The length-11 witness is
```
x=(1,2,3,2,3,2,3,2,3,2,1),   initial s=2 mod 7.
```
It is unique as a word with a named starting residue mod 7. Its prefix residues miss 5; shift by 2 avoids zero.

For p≥11 choose a gap 5 on the residue cycle from p−2 to 3. Fill the remaining distance p−5 from 3 back to p−2 with steps 3 and 5, using at least one 3. This is possible since p−8 is a nonnegative sum of 3s and 5s: 3 and 5 cover p=11,13, and all integers at least 8 are representable. Every visited residue is outside {0,2,−1}. Start just before a 3-step, run any number of cycles and end with gap 1. For p=3, repeat the (1,2) step at state 1, then append 1. For p=5 start at 3, take (1,2) to 1, repeat (3,2) there, and append 1. Thus none of those individual primes bounds n. These cycles do not claim to pass multiple primes simultaneously.

To unlock p=7 at cap four, start at residue 2 with word (1,2,1,2,3,2), arriving at residue 6. Then repeat (3,4) any positive number of times, and finish (3,2,1). The loop uses residues 6,2 and never 0; at exit the final three normalized residues are 2,4,5. Neighboring gap differences all equal one, including the joins. Therefore four is the first cap allowing unbounded lengths over the missing prime 7.

## Arithmetic status and replay

For the 11-gap word the twelve unshifted prefix values are (0,1,3,6,8,11,13,16,18,21,23,24). They do not fill the residues mod 5, 7 or 11; choose m=3 to absorb 2 and 3. At p=13 there are only twelve inside slots. At all primes ≤13 not dividing 2m choose an admissible starting class and then choose the two exterior half-gap lengths modulo those primes separately to keep both outside slots nonzero. At p|2m keep the inner phase 1 mod 6 and both outer phases 5 mod 6. This determines fixed allowable exterior gaps by CRT. At all p>14 there are fewer than p slots. Kill every unwanted shift with its own large auxiliary prime as in the [tent proof](ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md). This is globally admissible; the existence of arbitrarily large translates with the wanted consecutive primes remains conditional on Dickson.

One small real instance of the two-toll word, not claimed sharp in 7, is the maximal mod-6 run
```
1036579 | 1036613,1036619,1036631,1036649,1036661,1036667 | 1036669.
```
Its divided inside word is (1,2,3,2,1), and the toll schedules are (1,1,0,0,0). Reflection may affect how those driver tolls act on the rib heights; the modular cutoff does not require avoiding reflection. The odd prime 7 is screening the shape of the source word before the outside folds.

```js
function endpoint(p,n,C){let max=0,w=null,ct=0;function rec(a,s,word,st){if(word.length===n){if(word.at(-1)===1){ct++;w??={word,st};}return;}for(const b of word.length?[a-1,a+1]:[1])if(b>=1&&b<=C&&(s+b)%p)rec(b,(s+b)%p,word.concat(b),st);}
for(let s=1;s<p;s++)rec(0,s,[],s);return {p,n,C,ct,w};}
const wanted=[5,0,3,0,4,0,3,0,3,0,1,0,0];
for(let n=1;n<=13;n++)if(endpoint(7,n,3).ct!==wanted[n-1])throw Error('count '+n);
if(endpoint(7,13,4).ct!==23)throw Error('cap four');
```
