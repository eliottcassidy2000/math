# The five-Fermat sieve wheel reaches the binary Gilbreath rule at row 36

**Proved with a finite replay.** Take the cyclically ordered units of Q=2·3·5·17·257·65537 and form their cyclic **half-gaps**, including the wrap gap. Under the absolute-difference rule the entire wheel first enters {0,1} exactly at time **36**. Its first all-zero row is exactly **2³¹**. The replay only treats 32,768 neighborhoods of the smaller four-Fermat wheel; it never enumerates the expanded wheel. More generally, adjoining any prime p>1036 coprime to 2·3·5·17·257 gives the same exact binary entry time 36.

This is a deterministic modular-wheel result for a periodic model, **not** a verification of any new range of actual prime indices. The half-gaps of the actual odd primes are not the half-gaps of a fixed sieve wheel. The prime-specific bridge is still missing; see [Chase–Hunter–Tao's deterministic criterion and random model](https://arxiv.org/abs/2607.08712) and [Odlyzko's finite verification](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/).

## 1. CRT turns the new unit row into isolated deletions

Let Q₀=2·3·5·17·257=131070. The allowed marks mod Q₀ form an ordered cyclic row, and their largest ordinary gap is 14 (checked below). Before imposing the new p condition, the units lifted mod Q₀p are p copies of that row. For each old unit residue a, exactly one of its p lifts is deleted, because a+kQ₀=0 mod p has a unique solution. In the numerical order, different deleted marks are at least p apart, since both are divisible by p; this remains true across the seam after periodic extension.

This is an ordered tournament deletion with edge labels: orient each pair of distinct odd candidates by their numerical order, and label the forward arc a→b by (b−a)/2. Cutting the cycle at any point makes this an ordinary transitive comparison tournament. Removing a vertex merges two consecutive arc labels by the exact additive identity (c−a)/2=(b−a)/2+(c−b)/2. Bare orientations would not carry this integer information. Since p>14, no two deleted marks are adjacent in the original ordered row. Thus each new ordinary gap is at most 28. A window of at most 37 new gaps spans at most 1036 integers, so it contains at most one deleted old mark. It is either an unchanged old window, or an old window with one merged pair.

## 2. Local verification transfers to the whole new wheel

The old wheel has 32,768 half-gaps, bounded by 7. Its first binary row is 27, as checked directly. For each old residue to be removed, replay its single deletion on a local window of offsets −36,…,36 about the merged half-gap. At time t≤36 the only possibly changed outputs in corresponding coordinates are at offsets −t,…,0, because an output reads exactly t+1 consecutive initial half-gaps. Outside this cone, the window is an unchanged translate of the old wheel. Once t≥27 and all affected outputs are binary, the isolated deletion's whole infinite row has entered the invariant binary alphabet. The numbers of residue positions with first verified entry at 27,28,30,36 are respectively **32,752, 8, 4, 4**. In the four time-36 cases the affected cone still contains a nonbinary output at time 35. This is an exact single-deletion test, not a random sample of lifts.

All windows in the expanded wheel are covered by these cases. The cutoff guarantee p>1036 means every relevant cone contains at most one deletion. Moreover every residue deletion occurs somewhere in the expanded wheel by CRT, so its time-35 obstruction occurs there too. Entering {0,1} is permanent under the rule. Hence time 36 is both an upper and a lower bound for every stated p.

## 3. Parity forces the exact all-zero time

At p=65537 the unit-row length is m=φ(Q₀)(p−1)=2³¹. On a cyclic binary vector the difference update is I+S, where S is the cyclic shift, because absolute difference of two bits is XOR. This is also the parity update for *all* integer rows, before binary entry. The initial cyclic half-gap sum is Q/2, which is odd. Identifying the parity row with a polynomial W in F₂[z]/(z^m−1), oriented so S is multiplication by z, this means W(1)=1. Since m is a two-power, z^m−1=(1+z)^m over F₂. Thus (1+z)^t W is nonzero for every t<m, and zero for t≥m: W is a unit in this truncated Jordan ring.

Consequently no integer row can be all zero before m. From time 36 on the integer row is binary already, so at m its zero parity is the exact integer zero row. This illustrates precisely where a parity proof can succeed: once the unknown higher bits have been eliminated by a separate mechanism. For actual primes that elimination is still unavailable uniformly.

## Three archive draws

- [Gilbreath sea and the Fermat tower](https://github.com/eliottcassidy2000/math/commit/7abf395692b24a8fda0b9c4d099982bb894d3d91): the binary sea turns the update into a characteristic-two power. Here the finite cyclic length and odd mass make its nilpotent index exact.
- [Finite strip entry](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8): entry into the binary alphabet is separate from behavior within it. We verify entry with local affected cones, then use a cyclic matrix for extinction.
- [Prime-ending sieve-wheel currents](https://github.com/eliottcassidy2000/math/commit/5b0443eb8481faf7c268aac40bf8bc4304384888): keep the actual ordered residue walk and track the change after a local shortcut. Here the two arc labels add when the intermediate candidate is deleted.

## Exact replay (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q0=131070,T=36;
const residues=[];
for(let a=1;a<Q0;a+=2)if(gcd(a,Q0)===1)residues.push(a);
const n=residues.length;
const g=residues.map((a,i)=>((residues[i+1]??(Q0+residues[0]))-a)/2);
const max=a=>a.reduce((x,y)=>Math.max(x,y),0);
if(n!==32768||max(g)!==7)throw Error("base wheel");
const a=Uint16Array.from(g);let base=0;
while(max(a)>1){let f=a[0];for(let j=0;j<n;j++)a[j]=Math.abs(a[j]-(j+1<n?a[j+1]:f));base++;}
if(base!==27)throw Error("base entry");
const distribution={},late=[];
for(let i=0;i<n;i++){
 const w=new Uint16Array(2*T+1);
 for(let j=-T;j<=T;j++)w[j+T]=j<0?g[(i-1+j+n)%n]:j>0?g[(i+j)%n]:g[(i-1+n)%n]+g[i];
 let t=0;
 for(;t<=T;t++){
  if(t>=base){
   let m=0;for(let k=T-t;k<=T;k++)m=Math.max(m,w[k]);
   if(m<=1)break;
  }
  for(let k=0;k<2*T-t;k++)w[k]=Math.abs(w[k]-w[k+1]);
 }
 if(t>T)throw Error(i);
 distribution[t]=(distribution[t]??0)+1;
 if(t===T)late.push(residues[i]);
}
if(String(late)!=="17213,49081,81989,113857")throw Error(late);
if(distribution[27]!==32752||distribution[28]!==8||distribution[30]!==4||distribution[36]!==4)throw Error(distribution);
return {Q0,n,base,distribution,late,period:n*(65537-1)};
```
