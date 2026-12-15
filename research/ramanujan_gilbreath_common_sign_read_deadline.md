# The exact deadline for the common sign is the third wheel read

Start from the [45 specified / 55 fully late reflection result](https://github.com/eliottcassidy2000/math/blob/c47c7d62ffbdb13bebe0ca55d7b6f9037256788c/research/gilbreath-wheel-integral-width45-and-late-shared-sign55.md) in the native anchored difference lattice of the 255255 marked cut. Suppose the same one common reflection is revealed *after* k of the six prime-coordinate reads, and is unknown while the kth read state is formed. Optimize the CRT order. Then
```
 k                       0  1  2  3  4  5  6
 optimal width          45 45 45 45 55 55 55
 optimizing orders      96 96 96 48 24 24 24
```
These widths hold over Q and Z. Thus two nontrivial prime factors (plus the rank-one 3 factor) can go through before the sign at width 45, but not one more. More finely, if a specific set S of primes must have been read by the reveal and order remains free, remove 3 from S. Width 45 is available exactly when the remaining set is empty, a singleton, or one of {7,11}, {5,13}, {5,17}. For all 64 given sets the optimal-width histogram is
```
 width:  45  55  66  75  90  99 110 135 150 165 198
 sets:   18  12   4   2   8   6   2   4   2   4   2
```
A named early subset thus can be worse than fully delaying the sign but letting the analyst choose the order.

## Hybrid rank and integral readout

For a prefix P, let F(P) be the flattening of the native difference tensor for one specified arc, and G(P) the horizontal concatenation of F(P) and the reflected arc's matrix. Before the sign is known, the state must span both suffix row spaces jointly in the paired output space, so the minimal cut dimension is rank G(P). After learning the sign the other suffix is no longer needed, and the cut dimension is rank F(P) (the two choices have equal rank by local reflection). The rank necessity is the usual separation factorization for a linear tensor train; the sufficiency is obtained by storing suffix spans. At the reveal, project the paired suffix vector onto the named component. This is an **integral** coordinate projection from the saturated paired suffix lattice into the saturated selected suffix lattice. Slicing by later input symbols preserves the later lattices, so arbitrary integral bases yield an exact integer program of the same width. This conclusion allows saturation; it does not claim that every scheduled prefix's raw observed row lattice is saturated.

For reproducibility, let d_p=p−2 and a_P=∏_(p∈P)d_p, b_P=22275/a_P. For each order, use lower ranks from the exact modular calculation over F₆₅₅₂₁, and upper dimensions min(a_P,b_P) or min(a_P,2b_P). For all the optima in the displayed tables the upper and lower answers agree. In fact the known profile of the fixed-sign order 3,5,13,17,7,11 stays ≤45 up to and after the handoff when k≤3, and the fully shared 55-order 3,7,13,17,5,11 gives an upper bound for every later k. The exhaustive lower bound with S forced as a prefix is included below. This is a linear deadline result on a fixed functional, not advice on adaptive prime acquisition or a certificate of a common sign for the Collatz rail. The *integral reassembly* problem on a fixed suffix is still distinct; see the [signed wheel/Petersen lattice](https://github.com/eliottcassidy2000/math/blob/e56d72a2a717b2edc99e603239b244f1323df6c1/research/ramanujan_wheel_45_signed_integral_lattice_cuspidal_rail.md).

## Replay

Use `ps,es,V,mat,rr,perm` from the source's exact JS replay above, with anchored residue differences (not cleared means). Insert the following after their declarations:
```js
const F=[0],G=[0],U=[0],D=[0],P=65521;
for(let s=1;s<64;s++){
 F[s]=rr(s,false,P);G[s]=rr(s,true,P);
 const a=es.reduce((p,d,i)=>(s>>i&1)?p*d:p,1), b=V/a;
 U[s]=Math.min(a,b);D[s]=Math.min(a,2*b);
}
const lo=Array(7).fill(Infinity),hi=lo.slice(),ct=Array(7).fill(0);
const ls=Array(64).fill(Infinity),hs=ls.slice();
for(const o of perm([0,1,2,3,4,5])){
 let m=0;const p=[0,...o.map(i=>m|=1<<i)];
 for(let k=0;k<=6;k++){
  let l=0,h=0;
  for(let i=1;i<=6;i++){
   l=Math.max(l,(i<=k?G:F)[p[i]]);
   h=Math.max(h,(i<=k?D:U)[p[i]]);
  }
  if(l<lo[k]){lo[k]=l;ct[k]=0;}if(l===lo[k])ct[k]++;
  hi[k]=Math.min(hi[k],h);
  ls[p[k]]=Math.min(ls[p[k]],l);hs[p[k]]=Math.min(hs[p[k]],h);
 }
}
if(lo.join()!=='45,45,45,45,55,55,55'||lo.join()!==hi.join()||
   ct.join()!=='96,96,96,48,24,24,24'||ls.join()!==hs.join())throw Error("width");
const histogram={};for(const x of ls)histogram[x]=(histogram[x]??0)+1;
if(JSON.stringify(histogram)!=='{"45":18,"55":12,"66":4,"75":2,"90":8,"99":6,"110":2,"135":4,"150":2,"165":4,"198":2}')
 throw Error("histogram");
```
The number of optimizing orders is exact as well: for each k the number of orders whose dimensional upper bound attains the optimum equals the displayed modular lower-bound count. This last check rules out classifying an order on a lower bound alone.
