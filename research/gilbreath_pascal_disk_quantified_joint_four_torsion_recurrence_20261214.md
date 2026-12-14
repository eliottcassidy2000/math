# Quantifying the joint four-torsion recurrence in the Pascal disk

The [paired-band theorem](https://github.com/eliottcassidy2000/math/blob/80f83858d520f0a0fdd3676fc9fc4ede9d57eff3/research/gilbreath_pascal_inner_disk_next_four_torsion_bands_and_pell_exclusion_20261214.md) puts both of its recurring factor-four bands at depth n >= 16 whenever the fractional part of 2^n sqrt(5) lies in J=[27/64,11/16]. This note bounds the frequency and drought length of that joint **sufficient condition**, not the complete band-hit set.

Let H(N) be the number of visits to J for 0 <= n < N, and D(N) the number of adjacent binary digit changes between positions n+1 and n+2 of sqrt(5), fractional digits numbered from 1. Then D(N) <= 4H(N)+3. In particular, effectively H(N) >> (log N)^(3/2)/(log log N)^(1/2) as N tends to infinity, by [Bugeaud–Evertse, Theorem 3.1](https://arxiv.org/pdf/0709.1560#page=4). Removing the first 16 depths does not affect this order of lower bound. The coefficient 4 is sharp for the symbolic test, not asserted sharp for sqrt(5).

A block of k misses starting at depth n has k <= n+8, and in fact k=o(n) uniformly over such blocks as n tends to infinity, by [Ridout's theorem](https://doi.org/10.1112/S0025579300001182). Neither result asserts normality or a positive density of visits.

## Frequency proof

Take five-bit states a, append a bit b, write z=2a+b and v=z mod 32. Count a change c from the first two bits of z and a hit h when 27<=z<=43; the dyadic boundaries are never hit by the irrational orbit. On each of 64 edges c-4h <= V(v)-V(a), with V as below. Telescoping gives the constant 3. The cyclic list of edges 1,2,5,11,22,44,24,48,32 gives four changes for one hit, so periodic repetition disproves any smaller coefficient with any fixed additive error.

## Drought proof

Use the same graph but keep only edges h=0. Once the self-loops at 00000 and 11111 are removed, the graph is acyclic and its longest path has eight edges. No remaining edge enters either loop state. The replay checks these facts directly on the exact non-hit graph, so there is no terminal-window convention. At least k-8 initial edges of a drought with k>8 must be loops at a single constant state. In particular L>=k-8 initial digits agree (in fact L>=k-3).

A constant stretch of length L immediately after digit n implies distance at most 2^(-n-L) from a/2^n, by rounding downward for zeros or upward for ones. The integer norm gives distance > 2^(-2n)/6 (a/2^n is between 2 and 3). Thus L<=n+2, implying k<=n+5 when k>8 and hence the stated universal k<=n+8. For every epsilon>0, Ridout forbids all sufficiently late dyadic approximations closer than 2^(-(1+epsilon)n), giving L=o(n).

## Replay

~~~js
const V=[0,0,0,0,0,0,0,0,0,0,0,0,2,2,2,2,3,3,3,3,3,3,1,1,3,3,3,0,0,0,0,0];
const h=z=>+(z>=27&&z<=43);
const c=z=>((z>>5)^(z>>4))&1;
for(let z=0;z<64;z++) if(c(z)-4*h(z)>V[z%32]-V[z>>1]) throw Error(z);
const A=Array.from({length:32},()=>[]);
for(let z=0;z<64;z++){
  const a=z>>1,b=z%32;
  if(h(z)) continue;
  if(a===b){if(a!==0&&a!==31) throw Error('extra loop');continue;}
  if(b===0||b===31) throw Error('loop entry');
  A[a].push(b);
}
function len(a,trace=new Set()){
  if(trace.has(a)) throw Error('cycle');
  return Math.max(0,...A[a].map(b=>1+len(b,new Set([...trace,a]))));
}
if(Math.max(...A.map((_,a)=>len(a)))!==8)throw Error('length');
function sq(x){
 let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));
 while(true){const z=(y+x/y)/2n;if(z>=y)return y;y=z;}
}
for(const N of [1024,4096,16384]){
 const s=sq(5n<<BigInt(2*(N+5))).toString(2).slice(2);
 let H=0,D=0,last=0,best=0,start=-1;
 for(let n=0;n<N;n++){
  const z=parseInt(s.slice(n,n+6),2);D+=c(z);
  if(h(z)){H++;last=0;}else if(++last>best){best=last;start=n-last+1;}
 }
 console.log(N,H,D,best,start);
}
~~~

This is a quantitative statement about the geometry and Smith bands of a Pascal disk. It does not estimate the original prime difference array, its parity-run lengths, or its leading terms.
