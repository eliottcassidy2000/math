# A chordless five-column majority cycle forces a new block flop tax

2026-12-11. [Shannon's four-rotation obstruction](shannon_threshold_flop_block_endpoints_kendall_cycle_20261211.md) raises the question whether every cyclic majority obstruction is reducible to four columns. It is not. Take the four rankings

    P=01234, Q=12340, S=34012, T=42031.

The strict majority graph is exactly the directed chordless 5-cycle 0→1→2→3→4→0. Every other pair ties. In the K_(2,5) block endpoint route U_P V_Q → V_T U_S the projected bound is 40, but the actual legal distance is 42. Every proper column projection has acyclic majority and attains its two-column bound. This is a new irreducible obstruction in the block arrangement, not a Segre resolution claim.

Concatenating k copies on disjoint ordered blocks gives b=5k, exact distance b²+17k, and additive lower bound b²+15k. The projection lower bound adds the internal tax; the concatenated median order attains that bound since every cross-block pair needs no extra same-row swaps.

## Why these are the two first possible cycle profiles

No directed majority triangle exists with four rankings: four transitive orders support at most eight of the three cyclic orientations, but three strict majorities would need at least nine. In an induced cycle of length at least four, every edge must have exactly one dissenting ballot. Otherwise a unanimous edge followed by a strict majority edge forces a strict chord. Two consecutive edges must have different dissenting ballots for the same reason. Every ballot must dissent somewhere because a linear order cannot contain the directed cycle.

At length four each ballot therefore dissents exactly once, forcing the four rotations. At length five three ballots dissent once, so those ballots are again forced rotations at their omitted edges. The fourth dissents at the remaining two nonadjacent edges. Its pair orientations are forced on every chord by the requirement of a 2–2 tie. There is only one profile up to rotating the cycle and permuting the ballots, since all five possible nonadjacent pairs of dissent positions are rotations of one another. The four rankings displayed above verify existence.

For the five-cycle, the additive lower bound is 25+5+2·5=40. A common order following four of the five strict majority edges adds exactly two, giving an upper bound 42. Odd distance is impossible by inversion parity. The following finite certificate excludes 40 by tracking the exact remaining endpoint inversions. Admission prunes only when the current cost plus those inversions exceeds 40; remembering the smallest cost at each state is valid since all future legality depends only on that state.

```js
const x="0123467895", y="9758634012", b=5, limit=40;
const rank=Array.from({length:2*b},(_,i)=>y.indexOf(String(i)));
function legal(s){
 let u=0,v=0;
 for(const c of s){
   const j=+c,d=1<<(j%b);
   if(j<b){if(v&d)v^=d;else u|=d;}
   else {if(u&d)u^=d;else v|=d;}
   if(u&&v)return false;
 }
 return true;
}
let h=0;
for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++)h+=+(rank[+x[i]]>rank[+x[j]]);
if(h!==38||!legal(x)||!legal(y))throw Error("endpoints");
const visited=new Map();
function walk(s,d,H){
 if(!H)return true;
 if(d+H>limit||(visited.get(s)??Infinity)<=d)return false;
 visited.set(s,d);
 for(let i=0;i<s.length-1;i++){
   const h1=H+(rank[+s[i]]>rank[+s[i+1]]?-1:1);
   if(d+1+h1>limit)continue;
   const t=s.slice(0,i)+s[i+1]+s[i]+s.slice(i+2);
   if(legal(t)&&walk(t,d+1,h1))return true;
 }
 return false;
}
if(walk(x,0,h)||visited.size!==5726)throw Error("short route certificate");
```
