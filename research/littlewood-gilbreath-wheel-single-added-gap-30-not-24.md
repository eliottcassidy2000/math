# The single-new-gap wheel threshold is 30, not 24

**Proved for wheel-compatible tapes**, not actual consecutive-prime gaps. The earlier [14/24 tradeoff](gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md) gives a valid two-letter extension {10,14}; its greedy 24 construction also uses 18. If the old alphabet is exactly {6,12}, adding only 24 does not suffice. The exact one-letter threshold is **30**.

## A cut that 24 cannot cross

A lone added even gap not divisible by three can be used at most once on an infinite mod-three-legal path: its fixed nonzero residue sends one nonzero state to the other, from which the next use would land at zero. The old {6,12} letters cannot alter the mod-three state and eventually hit a periodic barrier. For a multiple-of-six gap, normalize positions by multiplying by 6 inverse modulo 385, and the old allowed steps become +1,+2. Steps at most three cannot cross the three consecutive forbidden sites at 20,21,22. The key new obstruction is the cut **131 | 132** for steps {1,2,4}:

- The +1 and +2 edges would land at 132 or 133, forbidden by 11 and 7 respectively.
- The four +4 candidate pairs are 128→132,129→133,130→134,131→135. The first two and last have forbidden targets, while 130 is a forbidden source.
- The cut repeats every 385 positions. Thus there is no infinite forward path regardless of the starting phase. This is a cut, not just a dead-end that some other path could avoid.

The longest legal normalized path with marked preceding gap 4 and first gap 6 has exactly **144** gaps for this failed alphabet, computed by backward sink elimination below. Without the start markings the longest is 145. These counts are not needed for impossibility. The two-extra-letter bound 14 is unaffected.

## A positive 128-gap infinite witness using only 6,12,30

Take raw residue 2063, just after the initial 4 from 2059. The following word is in normalized units: multiply each digit by six, and repeat the entire word forever.

```
12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555
```

All cyclic endpoint residues avoid 3, 5, 7, 11. It has 128 gaps and sum 385 in normalized units, hence raw sum 2310. It has exactly period 128: any shorter period dividing 128 would give an even repeat factor dividing the odd sum 385. A positive wheel-closed tape necessarily has normalized sum at least 385; with steps at most 5 this needs at least 77 gaps, so **128 is the least possible dyadic period** in this alphabet and closure class.

All four odd starts 1,3,5,7 first merge at 1 after two taps. The wall remains in {1,3} afterward. There are 44 visits to 3, the last at depth 127, and the wall is permanently 1 from 128. This demonstrates attainability for one explicit tape, not optimality of that last-rise time. Independently of the dyadic and wall conditions, the shortest closed tape with the marked preceding 4 and first 6 has **95 gaps** across 34 normalized start phases. The exact count of words with start phase marked is 1616806707200. At length 95 a second winding is impossible, because it alone needs at least 154 gaps. A transfer for the monotone path on distances 0…385 gives the count.

## Replay

```js
const M=385,ok=x=>[5,7,11].every(p=>x%p),V=Array.from({length:M},(_,x)=>x).filter(ok);
const S=V.filter(x=>ok(x+1)&&ok(x-129)); // 4/6 = 129 mod 385
const A=[1,2,4],d=Array(M).fill(-1),q=[];
const rows=V.map(x=>[x,A.map(a=>(x+a)%M).filter(ok)]);
for(const [x,N] of rows)if(!N.length){d[x]=0;q.push(x);}
let changed=true;
while(changed){
 changed=false;
 for(const [x,N] of rows)if(d[x]<0&&N.every(y=>d[y]>=0)){
  d[x]=1+Math.max(...N.map(y=>d[y])); changed=true;
 }
}
if(V.some(x=>d[x]<0)||Math.max(...V.map(x=>d[x]))!==145||
 Math.max(...S.map(x=>1+d[(x+1)%M]))!==144)throw Error("cut table");

let best=Infinity, ways=0n, phases=0;
for(const start of S){
 const D=Array(386).fill(Infinity),C=Array(386).fill(0n);D[1]=1;C[1]=1n;
 for(let x=1;x<385;x++)if(D[x]<Infinity)for(const a of[1,2,5]){
  if(x+a>385||!ok(start+x+a))continue;
  if(D[x]+1<D[x+a]){D[x+a]=D[x]+1;C[x+a]=C[x];}
  else if(D[x]+1===D[x+a])C[x+a]+=C[x];
 }
 if(D[385]<best){best=D[385];ways=0n;phases=0;}
 if(D[385]===best&&best<Infinity){ways+=C[385];phases++;}
}
if(best!==95||ways!==1616806707200n||phases!==34)throw Error("95 count");

let h=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),r=2063;
const all=x=>[3,5,7,11].every(p=>x%p);
if(!all(r-4)||!all(r)||h[0]!==1||h.length!==128)throw Error("start");
for(const g of h){r+=6*g;if(!all(r))throw Error("wheel");}
if(r!==4373)throw Error("period sum");
let c=4,W=[1,3,5,7],hot=[];
for(let i=0;i<128;i++){
 W=W.map(x=>Math.abs(x-c));
 if(i>=1){
  if(W.some(x=>x!==1&&x!==3)||W.some(x=>x!==W[0]))throw Error("wall");
  if(W[0]===3)hot.push(i+1);
 }
 c=Math.abs(c-6*h[0]);h=h.map((x,j)=>Math.abs(x-h[(j+1)%h.length]));
}
if(hot.length!==44||hot.at(-1)!==127||c!==2||W[0]!==1||h.some(Boolean))
 throw Error("permanence");
```
