# The exact timing profile for a single Rule 30 pulse

2026-12-11. [Shannon's two-pulse latch](shannon_rule30_zero_boundary_two_pulse_latch_20261211.md) and [the one-pulse speed optimum](kaczynski_rule30_one_pulse_wide_latch_sharp22_20261211.md) fix two budget endpoints. Euler's backward column graph shows the earliest feasible delay is five zeros against arbitrary right input. The entire later profile is as follows: after d initial zeros, use one 1 and then k zeros.

| d | optimal k | finishing tick d+1+k |
|---|---:|---:|
| 5 | 24 | 30 |
| 6, 7 | 16 | d+17 |
| 8, 9 | 13 | d+14 |
| 10 and beyond | 11 | d+12 |

Each upper bound holds on all strips of width at least 22 with arbitrary right input. Each lower bound holds on all widths at least d+k+3 even with a fixed right bit. In particular the first *usable* pulse finishes exactly at tick 30 on long strips, shaving a tick off the width-21 upper bound, and every delay from 10 onward obeys one exact linear law. The lower replay is not an equivalence claim for widths between the upper and lower cutoffs.

## Four finite upper certificates, five finite lower seeds

Given any width and adversarial right boundary, the possible state set after d zero inputs is decreasing in d: it is the d-fold image of the full state set under a union-preserving transition. Therefore an upper bound on k only has to be checked at d=5,6,8,10. Their crop widths are respectively 22,21,9,8. A larger strip gives an allowed right-input sequence for the crop, so the certificate extends to every larger strip. The five small-delay lower seeds below give low bits 011 at the tick preceding the claimed bound (the leftmost bit is least significant). The first three cells then cannot see beyond the appropriately cropped initial light cone.

## Moving frame eliminates infinitely many lower checks

For d≥10 choose h=(0,4,4,0) indexed by d mod 4. Start with the packet s=(1,7,1,7) at coordinate d−h, with every other bit zero; coordinate zero is the first cell. The leftmost one travels exactly one site left per zero-input tick until it reaches coordinate zero. In the frame moving with it the update of the first 18 coordinates is autonomous:
 
    f_i' = f_(i-2) xor (f_(i-1) or f_i),     f_i=0 for i<0.

Equivalently the packed update is (x<<2) xor ((x<<1) or x). The frame stops after d−h steps, then there are h ordinary zero updates before the pulse. On 18 bits the two packet orbits (starting at 1 and 7) repeat with period four after times 16 and 15 respectively. The four phases, and the finite seam before them, all give a failure ten ticks after the pulse. Eighteen coordinates suffice because h≤4 and only the first three cells after h+11 updates are read. Finite boundaries cannot affect the result if width is at least d+k+3.

```js
function next(w,S,L,mark,g){
  const H=1<<(w-1),M=(H<<1)-1,V=[];
  for(const x of S){
    const y=(((x<<1)|L)^(x|(x>>>1)))&M;
    if(mark[y]!==g){mark[y]=g;V.push(y);}
    if(!(x&H)){const z=y^H;if(mark[z]!==g){mark[z]=g;V.push(z);}}
  }
  return V;
}
for(const [d,k,w] of [[5,24,22],[6,16,21],[8,13,9],[10,11,8]]){
  let S=Uint32Array.from({length:1<<w},(_,i)=>i);
  const mark=new Uint8Array(1<<w);
  for(let j=0;j<d+1+k;j++)S=next(w,S,+(j===d),mark,j+1);
  if(!S.every(x=>(x&7)===5))throw Error("upper "+d);
}
for(const [d,k,a] of [[5,24,1009634],[6,16,4848],[7,16,31520],[8,13,4284],[9,13,32712]]){
  let x=BigInt(a);
  for(let j=0;j<d+k;j++)x=((x<<1n)|BigInt(j===d?1:0))^(x|(x>>1n));
  if((x&7n)!==3n)throw Error("small lower "+d);
}
const W=18,M=(1<<W)-1,edge=x=>((x<<2)^(x|(x<<1)))&M;
const step=(x,l)=>(((x<<1)|l)^(x|(x>>>1)))&M;
const series={};
for(const [seed,start] of [[1,16],[7,15]]){
  const V=[seed];
  while(V.length<=27)V.push(edge(V.at(-1)));
  if(V[start]!==V[start+4])throw Error("edge cycle");
  series[seed]=V;
}
for(let d=10;d<=24;d++){
  const h=[0,4,4,0][d%4],seed=[1,7,1,7][d%4];
  let x=series[seed][d-h];
  for(let j=0;j<h;j++)x=step(x,0);
  x=step(x,1);
  for(let j=0;j<10;j++)x=step(x,0);
  if((x&7)===5)throw Error("periodic lower "+d);
}
```

For d>24 the edge cycle is already active in every phase and one reduces d modulo 4 to 21–24. There is no finite-delay extrapolation here.
