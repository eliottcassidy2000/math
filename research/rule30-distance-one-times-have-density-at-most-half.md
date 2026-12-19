# Distance-one times for the same Rule 30 pair have density at most one-half

The [sharp finite-width census](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/rule30-exact-first-distance-one-width-through-24.md) finds the same seed pair at distance one at both times 23 and 24. Two is the sharp maximum consecutive streak. More generally, for any pair of Rule 30 inputs and any N consecutive times, the number of times the two rows have Hamming distance exactly one is at most **floor((N+5)/2)**. The claim is valid for bi-infinite rows too; infinity simply does not count as distance one. The density bound comes from a six-time local certificate, not simulation of a long orbit.

## What two consecutive hits force

If the differing bit is at j at time s, the next row differs at j+1 always. It is still a singleton iff the common bits at j−1 and j+1 are both one: those are the gates that kill the other two effects. But now at time s+1 the common bit at j is zero because f(1,c,1)=0. That opens the left gate for the difference at j+1. Hence time s+2 has discrepancies at j and j+2, with a possible extra j+1. The published time-23/time-24 witness therefore saturates consecutive persistence.

## The complete six-time local tape and its height certificate

Let a time bit be 1 iff the two entire rows differ at a single position. Once such a bit is 1, translate the differing site to the origin. Five more times of difference fit in [−5,5] and depend only on the common initial bits in [−10,10] except for the flipped origin. Their exact possible tapes, including the initial 1, are
    100000  100001  101000  101010  101011
    101100  110000  110100  110101.
A finite replay follows. For the tape certificate allow all binary six-words starting with 0 (no claim about them), plus the nine words above. Use the 32 states of the five-bit overlap graph, with edge bit b; the edge cost is 2b−1. The integer height h in the replay satisfies h(v)−h(u)≥2b−1 on each edge. Also max h=5 and max_u(2 popcount(u)−h(u))=5. Telescoping along any N-bit tape for N≥5, then restoring the five starting bits, gives 2·number of 1s≤N+5. Smaller N are immediate. The overlap *relaxation* admits alternating tapes, so this proof alone does not show attainability of density one-half on an actual Rule 30 pair.
```js
const f=z=>(z<<2)^((z<<1)|z), W=new Set(), g=1<<10;
for(let n=0;n<1<<20;n++) {
 let x=(n&(g-1))|((n&~(g-1))<<1), y=x^g, w="1";
 for(let t=1;t<=5;t++){
   x=f(x);y=f(y);const d=x^y;
   w+=(d!==0&&!(d&(d-1)))?"1":"0";
 }
 W.add(w);
}
if([...W].sort().join(" ")!=="100000 100001 101000 101010 101011 101100 110000 110100 110101")throw Error(W);
const h=[0,1,0,2,0,1,1,3,0,1,1,3,1,2,2,4,0,1,0,2,0,2,2,4,0,2,1,3,1,3,3,5];
for(let u=0;u<32;u++)for(let b=0;b<2;b++){
 const w=2*u+b, v=w&31;
 if(!((w>>5)&1)||W.has(w.toString(2)))
   if(h[v]-h[u]<2*b-1)throw Error([u,v]);
}
if(Math.max(...h)!==5 || Math.max(...h.map((z,u)=>2*u.toString(2).replace(/0/g,"").length-z))!==5)throw Error(h);
```
The widest encoded state is within 31 bits in this replay: at time five its rightmost bit index is 30. The two rows agree outside the forward cone of the flipped bit, and the background window above covers all influencing cells inside that cone. Archive routes: [odd palindrome/prefix packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [one marked guard at a true crossing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [finite local constraints vs permanent dynamics](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). No stationary-center claim follows.
