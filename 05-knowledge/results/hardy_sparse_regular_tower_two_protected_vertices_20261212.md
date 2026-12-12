# Arbitrarily sparse edits change the limit of a regular tournament tower

[Nemenyi's paired extensions](https://github.com/eliottcassidy2000/math/commit/33021f77fbff1e342b569b458b847ac17f20a66a) give a dense circular local-order tower and a universal homogeneous tournament tower, both exactly regular at every odd stage. In fact the two limits can be constructed on the **same labels**, agreeing on all but an arbitrarily slowly growing number of arcs in their initial boards. Two chosen labels can keep their full incident neighborhoods unchanged. Three labels cannot even keep them unchanged modulo finitely many arcs.

Fix the circular tower C as in that construction, with vertex positions dense on the circle, distinct and pairwise nonantipodal, and mark any two of its labels. Let f(N) be any nondecreasing unbounded nonnegative budget. Then there is a universal homogeneous tournament U on the labels of C such that:
- Every odd initial board of U is regular and every even initial board is near-regular, with the same pair births as C.
- The two boards on the first N vertices disagree on at most f(N) arcs, for every N.
- No arc incident to either marked label is changed.

## Exact cost of editing one extension

After 2k+1 old vertices, keep the new internal pair arc fixed. The first new vertex in that arc beats k old vertices and the second beats k+1; their old neighborhoods are complements. To alter either new vertex's comparisons to a specified finite set, let a be the number of forced additions to its old outneighborhood and b the number of forced deletions. Prescribe any protected comparisons as well. If the target can fit in a subset of the required size, the minimum number of subset swaps is max(a,b): after making the demanded changes, fill the deficit with unrestricted old vertices, or remove the surplus from unrestricted old vertices. More formally, feasibility means the set required in fits in the quota and the set required out fits in its complement. This supplies the necessary free rebalancing vertices. Every swap changes two comparisons for the chosen vertex and two for its partner; exactly 4 max(a,b) arcs change. No old-to-old arc changes. This also controls the intermediate even order, where only one newborn vertex has appeared.

## Make every finite neighborhood appear, leaving two vertices alone

Enumerate all finite requests A,B (disjoint labelled sets); fulfill each with a fresh witness beating A and losing to B. For the two protected labels there are four possible circular outneighborhood patterns, and each occurs on an open arc of positive length: the two relevant semicircles overlap, their exteriors overlap, and both asymmetric differences have interior. Thus infinitely many possible witness labels in C already have the required protected comparisons. Choose one as late as needed so that the earlier pair prefix contains all requested labels, both subset quotas have enough padding, and the budget at the first vertex of the new pair pays for all previous edits plus 4(|A|+|B|). Modify only this birth block by the subset swaps above. Read the original circular rule at every unselected birth. Even if the chosen witness is the second newborn, the complementary swap rule still applies. Nested regularity follows inductively since a legal birth depends only on the current degrees, not on any previous orientations.

This realizes the one-vertex extension property, hence U is universal homogeneous by back-and-forth. By waiting as long as necessary one can even make the edit count on every initial board grow more slowly than any specified nondecreasing divergent rate. In particular normalized edit distance alone cannot recover the infinite local property, though every finite board obeys the same degree law.

## Why the protected number is sharp

For any three fixed labels of C, the pattern a moving external vertex sees can change only at those three points and their three antipodes. These six distinct breakpoints give at most six patterns among external vertices, while there are eight formal patterns. If all three labels were incident to only finitely many changed arcs, any missing pattern could appear in U at only finitely many external vertices. Universality demands infinitely many witnesses to every pattern (keep previously used witnesses in the next request). Contradiction. Thus any universal comparison with this circular limit has at most two vertices of finite edit degree; the construction attains two with zero edits. This is an exact obstruction for marked towers, not a claim about the single-seed Rule 30 cone.

## Replay
7,646 feasible local demands checked against every possible quota subset through nine old labels:
```js
let checks=0;
for(let k=0;k<=4;k++){
 const n=2*k+1, old=(1<<k)-1, full=(1<<n)-1;
 const pc=v=>{let z=0;while(v){v&=v-1;z++;}return z};
 const A=Array.from({length:1<<n},(_,j)=>j).filter(j=>pc(j)===k);
 const lock=n>1?(1|(1<<(n-1))):1;
 for(let word=0;word<3**n;word++){
  let w=word, req=0, forb=0;
  for(let j=0;j<n;j++){const digit=w%3;w=Math.floor(w/3);if(digit===1)req|=1<<j;if(digit===2)forb|=1<<j;}
  if((req&lock&~old)||(forb&lock&old))continue;
  let best=Infinity;
  for(const a of A)if(!(a&forb)&&(a&req)===req&&!((a^old)&lock))best=Math.min(best,2*pc(a^old));
  if(pc(req|(old&lock))>k||pc(forb|(full&lock&~old))>n-k){
   if(best!==Infinity)throw Error('infeasible');continue;
  }
  const expected=4*Math.max(pc(req&~old),pc(forb&old));
  if(best!==expected)throw Error('cost');
  checks++;
 }
}
console.log(checks);
```
