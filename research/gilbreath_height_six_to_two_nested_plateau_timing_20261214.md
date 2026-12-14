# Two clocks on the remaining height-six first-failure route

**Unconditional necessary condition, and a conditional exclusion of the rapid branch.** Suppose the first failure on the actual prime-3 half-gap wall has height 2 and raw origin 6. Let d be its depth, s the last earlier odd depth, and r the first row at which its winning route has height 3. For every fixed 7/12<θ<1,
```
r ≪_θ (s+1)^θ.
```
If the route does *not* visit height 4, then r≤3 and also s≪_θ(d+1)^θ. More generally the latter bound holds on any branch with r uniformly bounded. Under [the mod-4 RH mismatch bound](https://github.com/eliottcassidy2000/math/blob/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2/research/gilbreath_mod4_rh_polylogarithmic_anchored_mismatch_20261214.md) or [the mod-4 pair-bias conjecture](https://github.com/eliottcassidy2000/math/blob/5b16b2285e491bb144f79544a72868f9691a33ea/research/gilbreath_dyadic_blackout_and_consecutive_prime_bias_20261214.md), these bounded-entry branches cannot give arbitrarily late first failures. The branch visiting 4 and entering 3 at unbounded r remains open. This is distinct from [ruling out a first arrival at odd height three](https://github.com/eliottcassidy2000/math/blob/8f13c48affb58206fa9324817366eefd76a6fb91/research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md): here height three is an intermediate state, not the wall value.

## The at-most-three-row launch

Use the [first-failure terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md). The row-s strip in the cone is exactly (1,...,1,3) and the winning 3 is the rightmost entry, supported by the last s+1 raw half-gaps. The route pays exactly three units before reaching it, then pays just one and stays at two. All top gaps are positive, hence the first nonzero toll is on the first step.

If it pays 1 first, it reaches 5 over the pair (6,1), up to reversal. On every zero step at height 5, if the existing raw gaps are all 1 mod 5, subtract 1 from the tape before computing a positive-depth skipped sibling. The old inputs after this shift are 0 mod 5, so only the newly added endpoint can contribute, up to sign. A zero sibling thus forces another 1 mod 5. Four successive gaps in this class make the five primes exhaust the residues mod 5. They cannot include 5 or start at 3: any such four-gap block from the odd-prime tape containing either small prime also includes the actual half-gap 2 from 7 to 11. Thus the 5 plateau must be left by row 3. If it pays 2 or 3 first it arrives at 4 or 3 immediately. These are all the possibilities: if 4 is visited at all it is entered at some e≤3, and otherwise r≤3.

## The nested period bounds the time spent before three

Suppose 4 is visited. Just before the transition from 4 to 3, the row-(r−1) height-four cell has a raw support of length r. Inside that cone, the entire row e is divisible by 4: the route has zero skipped siblings from that row to the height four, so apply the [signed sibling inversion](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md). In particular the parity row e is zero. Thus the raw half-gap parity word on this subblock has the dyadic period Q=2^ceil(log₂ e)≤4. If Q is longer than the subblock, period assertions are vacuous but r is already bounded. Prime residue labels mod 4 have period dividing 2Q≤8 by accumulating the gap bits.

One can actually choose period dividing 4 for the prime labels:
- e=1: the entry pair (6,2) fixes the common raw residue modulo 4 as 2, so all half-gap parities are 0.
- e=2: the two row-one entries are 5 and 1 (in some order) because the second payment takes 5 to 4. The whole row one is then 1 mod 4 on the support, so raw half-gap parities alternate.
- e=3: the two row-two entries are 5 and 1. The whole row two is 1 mod 4, forcing b_(i+2)=1+b_i in F₂. The first four gaps' parities sum to two as integers, so accumulating the signs preserves period 4.

Now transpose this bounded-period block to the near prefix. The anchored wall bits at s+1,...,d are zero (including the height-two apex), so inverse Pascal makes row s+1 even everywhere in that cone. Let P be the first power of two ≥s+1. If P≤d, the whole anchored raw parity word has period P on the available interval. Move the length-r subblock's starting index back by multiples of P until it is <P; the comparison is legitimate at all moved coordinates and the new subblock ends before P+r≤3(s+1). If P>d it already lies in the first 2(s+1) indices. The translated block agrees in its gap bits and consequently has the same bounded period of mod-4 prime labels, even if their common sign is flipped.

By [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3), with precisely the fixed-congruence and forced-composite CRT transfer in [the height-five timing theorem](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md), every sufficiently large numerical interval of size x^δ, δ>7/12, contains an eight-prime consecutive string in one mod-4 class and a prime in the other. Use disjoint halves of the window, each still of size ≫x^δ with δ chosen strictly below θ. A nonconstant word of period ≤8 cannot contain eight consecutive identical labels; a constant word cannot contain the opposing residue. In the first O(s) prime indices this marker therefore bounds r by O_θ((s+1)^θ), using p_n=O(n log n). The case r≤3 is immediate.

As a finite illustration, through the first 1,048,576 actual gaps, the longest subwords in the three raw parity types above have lengths 15, 18 and 20. These counts test the local height-four intermediary, not complete routes or the wall.

## Fixed entry to three gives the second timing bound

If r is uniformly bounded, there is another short-interval marker. In one interval find a consecutive string of at least r+1 primes all 1 mod 3 by Maynard and CRT. After that, find a prime 2 mod 3 by the same marker procedure in a nearby interval. At the first switch since the string, the top word of r+1 half-gaps has the first r all divisible by 3 and the last one not divisible by 3. Its row-r apex is not divisible by 3: at every difference the unique nonmultiple stays on the extreme edge. Consequently any sufficiently large interval of size x^δ contains the entire support of a row-r nonmultiple. If r is bounded ahead of time one may use a string for the largest such r, covering all smaller values with the same switch.

But every cell of row r in the support of the final 3 must be divisible by 3, by zero-cost inversion. The rightmost s+1 raw gaps cannot contain that marker, so s≪_θ(d+1)^θ. This contradicts the conditional no-small-period bounds when d grows unbounded, for the same choice of P as above. The contradiction does not transfer to arbitrary growing r: Maynard with a fixed number of forms did not give the string of length r+1 for a moving r. Replacing that marker by an effective depth-growing one, or using the forced r=o(s) with integer strip geometry, remains a concrete target.

## Replay of the three local pattern maxima

```js
function patternMax(N=1048576,L=16500000){
 const z=new Uint8Array((L>>1)+1);
 for(let p=3;p*p<=L;p+=2)if(!z[p>>1])for(let j=p*p;j<=L;j+=2*p)z[j>>1]=1;
 let a=-1,b=-1,c0=0,c1=0,c2=0,m=[0,0,0],prev=3,n=0;
 for(let p=5;p<=L&&n<N;p+=2)if(!z[p>>1]){
  const c=((p-prev)>>1)&1;
  c0=c===0?c0+1:0;
  c1=b>=0&&b!==c?c1+1:1;
  c2=a>=0&&a!==c?c2+1:Math.min(n+1,2);
  m=[Math.max(m[0],c0),Math.max(m[1],c1),Math.max(m[2],c2)];
  a=b;b=c;prev=p;n++;
 }
 if(n!==N)throw Error("short sieve");
 return {m,last:prev};
}
const b=patternMax();
if(b.last!==16290089||String(b.m)!=="15,18,20")throw Error("parity audit");
```
