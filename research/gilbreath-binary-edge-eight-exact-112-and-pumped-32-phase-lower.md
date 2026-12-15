# Exact finite phase table and all-depth lower bounds for the binary edge-eight spike

The [phase envelope](https://github.com/eliottcassidy2000/each-problem/commit/15d2745cbfcf45d947dcf85f96bd1bba778a86fe) is known to be sharp in 14 classes mod 32. I computed the exact optimum on *all* binary backgrounds through depth 112 by a direct dynamic program, with no cap on quiet zeros, no large-gap compression, and all 256 initial eight-bit rows included. From depth 64 through 112 the exact additive costs, indexed by depth modulo 32 starting at zero, are:
```
5, 4, 3, 2, 1, 0, 0, 0, 4, 4, 4, 4, 7, 7, 7, 7
6, 5, 4, 3, 2, 1, 0, 0, 5, 5, 5, 5, 6, 6, 6, 6
```
Each entry is also an all-depth lower bound in its residue class, from depth 64 onward. The independent upper envelope does not match this table in the other 18 classes, so the table's all-depth sharpness remains open.

## The state reduction is exact for the finite scan

Use the relative intercept recursion of the [seven-tap strobe](https://github.com/eliottcassidy2000/math/blob/7430068f699492da7e9357a43efda944319ed956/research/gilbreath-binary-edge-eight-scalar-strobe-return.md). At a fixed row, merge only states with identical nine integer relative intercepts and keep the one with the fewest quiet zeros. Every continuation gives identical relative intercepts from those states and adds the same quiet-zero deficit, so the discarded state cannot have larger future debt. The t-th boundary bit is free: the triangular binary Pascal transform has diagonal one. Initial relative bits to the left of the spike are independent of those boundary bits, since their input addresses are on the opposite side. Taking a max also over earlier rows matters: an inactive row can inherit a large threshold from a preceding live row. The first violated affine sign already obstructs the requested through-depth chart, even if a later row rejoins it.

## Why the lower table pumps

The sixteen traces below hit all positive live spikes in the candidate period. Two initial states suffice: zero and the state with only column one set. Both return to themselves after 32 ones with no quiet-zero charge. The same literal prefix can precede each detector; then the trace is in the same Rule 90 phase and has the same excess. The four late bursts have excesses 4,7,5,6 in successive four-row groups at depths 40–47 and 56–63. Earlier-row carryover gives the decreasing entries in the table. Zero excess is always obtainable from the boundary column with all quiet bits one. Taking the max over those witness debts proves the proposed lower vector for each d≥64.

## Replay (JavaScript)
```js
const W=[[1,"1111111111111101111111111111110100000000",4],[0,"11111111111111011111110111111101110111010",4],[0,"111111111111110111111101111111011101110100",4],[0,"1111111111111101111111011101111111011111000",4],[0,"11111111111111011111110111011111110011110000",7],[0,"111111111111110111111101110111111100111111110",7],[0,"1111111111111101111111011101111111001111111100",7],[0,"11111111111111011111110111011111110011111111000",7],[0,"11111111111111111111111111111111111111111111110100000000",5],[0,"111111111111111111111111111111111111111111111101110111110",5],[0,"1111111111111111111111111111111111111111111111011110101110",5],[0,"11111111111111111111111111111111111111111111110111101110110",5],[1,"111111111111110111111111111111011111110111011111110011110000",6],[1,"1111111111111101111111111111110111111101110111111100111111110",6],[1,"11111111111111011111111111111101111111011101111111001111111100",6],[1,"111111111111110111111111111111011111110111011111110011111111000",6]];
const goal=[5,4,3,2,1,0,0,0,4,4,4,4,7,7,7,7,6,5,4,3,2,1,0,0,5,5,5,5,6,6,6,6];
const init=i=>Array.from({length:9},(_,j)=>j?(i>>(j-1)&1):0);
const live=(t,j)=>(t&j)===j;
const step=(e,h,t)=>e.map((x,j)=>{if(!j)return 0;
 const a=live(t,j),b=live(t,j-1),d=x-e[j-1];return a===b?Math.abs(d):(a?d:-d)+h;});
function read(i,s){let e=init(i),z=0;
 for(let t=0;t<s.length;t++){const h=+s[t];e=step(e,h,t);z+=1-h;}return [e,z];}
for(const i of [0,1]){const [e,z]=read(i,"1".repeat(32));if(z||String(e)!==String(init(i)))throw Error("reset");}
for(const [i,s,c] of W){const [e,z]=read(i,s);if(!live(s.length,8)||-e[8]-z!==c)throw Error("witness");}
for(let d=64;d<96;d++){
 let low=0;
 for(const [,s,c] of W){const t=s.length+32*Math.floor((d-s.length)/32);low=Math.max(low,t+c-d);}
 if(low!==goal[d%32])throw Error("pumped lower");
}
let states=new Map();for(let i=0;i<256;i++){const e=init(i);states.set(e.join(),[e,0]);}
let m=0;
for(let t=0;t<112;t++){
 const next=new Map();let row=0;
 for(const [e,z] of states.values())for(let h=0;h<=1;h++){
  const a=step(e,h,t),zz=z+1-h,k=a.join(),old=next.get(k);
  if(!old||old[1]>zz)next.set(k,[a,zz]);
  for(let j=1;j<=8;j++)if(live(t+1,j))row=Math.max(row,-a[j]-zz);
 }
 states=next;const d=t+1;m=Math.max(m,d+row);
 if(d>=64&&m-d!==goal[d%32])throw Error("finite optimum");
}
```

This is a result for binary backgrounds with one spike. It does not bound gaps between consecutive primes or prove Gilbreath.
