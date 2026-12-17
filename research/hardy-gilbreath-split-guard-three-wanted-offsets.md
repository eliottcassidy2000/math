# The three wanted offsets that decide the frozen four-hole guard test

This refines the [ordered shared-19# split-guard frontiers](https://github.com/eliottcassidy2000/math/blob/8ee98a7bdb03afe3c2d74b7cbae5673afb4da039/research/hardy-gilbreath-two-split-guards-separation-frontier.md). Keep A first and starts separated by k·19#, k>0. Freeze the four cross holes: 80,84 on A and 26,96 on B. Use two distinct guard primes in {23,29,31}, with one hole on each side per prime. The verdict is existence of such a guard assignment, not existence of two prime windows.

**Exact checking bank.** Of the 22 marked wanted offsets (side is part of an address), only A:26, A:176 and B:84 affect the verdict over all separation phases. This three-address bank is sufficient, and all three tests are necessary in the sense that dropping any one while retaining the other 21 produces false acceptances. Keeping the holes fixed when dropping a wanted *test* is essential.

- At prime 23 the sole collision is A hole 84 with wanted 176.
- At prime 29 the collisions are A hole 84 with wanted 26 and B hole 26 with wanted 84.
- At prime 31 there are none.

In a full period of 23·29·31 = 20,677, there are 80 accepted k classes with all wanted tests. Dropping A:26, A:176, or B:84 individually adds 52, 87, or 22 false acceptances, respectively. The earliest positive counterexamples are k=52,79,636, respectively. At cap 29 alone there are no valid classes, but dropping A:26 or A:176 individually introduces one class mod 667, first at k=574 and 79 respectively. B:84 alone changes nothing at cap 29.

Consequently a left-to-right rule that checks all wanted offsets only up to a cutoff and then applies the same guard solver cannot certify all accepts before offset 176: k=79 is a concrete false accept even if all the other tests are read. This is a restriction on that prefix rule, not on adaptive or reordered testing: read the three marked addresses directly and the other 19 may be skipped. The reason is the same as for the separate CRT projections in the [concept atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md): the pairing must preserve the names of both local witnesses. This note does not move the first-hit test on the true prime sequence or show that any unguarded survivors are prime.

## Replay

The two bijections of the holes and the six ordered distinct-prime pairs exhaust assignments: the within-side hole differences 4 and 70 are coprime to 23, 29 and 31. For a pair of holes (x,y) at p, solve 19#·k+y−x=0 mod p and reject if a retained wanted mark hits the same residue on its side. The two acceptable congruences give one progression modulo the product of the primes. The scan below counts the union, not the number of assignments.

```js
const A=[0,2,6,14,26,92,96,104,170,174,176],
 B=[0,2,6,14,80,84,92,104,170,174,176],
 X=[80,84],Y=[26,96],P=9699690,L=23*29*31;
function phases(cap,skipSide=-1,skipMark=-1){
 const out=new Set(),primes=[23,29,31].filter(p=>p<=cap);
 for(const ys of [Y,[...Y].reverse()])for(const p of primes)for(const q of primes){
  if(p===q)continue;
  const rows=[[X[0],ys[0],p],[X[1],ys[1],q]];
  if(!rows.every(([x,y,r])=>[A,B].every((W,s)=>W.every(t=>
    (s===skipSide&&t===skipMark)||(t-(s?y:x))%r!==0))))continue;
  let k=0;
  while(!rows.every(([x,y,r])=>(P*k+y-x)%r===0))k++;
  for(;k<L;k+=p*q)out.add(k);
 }
 return out;
}
for(const [cap,count,want] of [[29,0,[[31,574],[31,79],[0,0]]],
                              [31,80,[[52,52],[87,79],[22,636]]]]){
 const base=phases(cap);
 if(base.size!==count)throw Error("baseline");
 for(const [side,W] of [A,B].entries())for(const mark of W){
  const extra=[...phases(cap,side,mark)].filter(k=>!base.has(k)).sort((a,b)=>a-b);
  const i=side?(mark===84?2:-1):mark===26?0:mark===176?1:-1;
  if(JSON.stringify([extra.length,extra[0]??0])!==JSON.stringify(want[i]??[0,0]))
   throw Error([cap,side,mark]);
 }
}
```
