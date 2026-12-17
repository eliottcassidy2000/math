# A complete terminal reset interval at the actual prime-2 wall

Keep a genuine initial prime prefix p_0=2,p_1=3,…,p_(d−1), and vary **only** the final odd endpoint q. This is neither a translated local prime window nor a model in which arbitrary interior prime choices can change. There is an exact and cheap sufficient certificate that all endpoints in one full interval produce height 1. It was verified on **every** prefix for append depths 2 through 22,043 (next prime at most 249,989), not just dyadic depths.

Let c_i be the right-edge entry at row i of the fixed prefix, i=0,…,d−1; c_0=p_(d−1). Appending q gives

    t_0=q,       t_(i+1)=|t_i−c_i|,       S=Σ c_i.

Assume c_(d−1)=1 and the following marked suffix-completeness inequalities:

    c_i ≤ 1 + Σ_(j>i) c_j     for 1 ≤ i ≤ d−2.

Then the **entire integer terminal response** on odd q≥c_0 is

    t_d = max(1,q−S).

This immediately reduces a first failure of the conjecture to either a failed suffix-completeness inequality or a genuine next prime above S+1. It does not prove either of those obstructions impossible at all heights.

## Proof by the exact inverse interval

Every off-wall entry of a prime-2 triangle is even at positive depth, so c_1,…,c_(d−2) are even. The last fold |t−1| equals 1 for exactly the two nonnegative even inputs 0 and 2. Backwards through |t−c_i|, the admissible even interval [0,U] pulls back to the even interval [0,U+c_i] when c_i≤U. The inequalities are exactly those conditions along the backward path. The first fold for q≥c_0 is t_1=q−c_0, so the output is 1 exactly up to S+1. For q≥S, all subtractions on the new right edge stay nonnegative and the output is q−S, proving the formula on the other side as well. In particular, comparing terminal q to S is an alternative **height certificate**, not just a parity checksum.

The completeness condition is sufficient, not necessary. It is not a tautology that follows from earlier wall ones. For example the prime-valued prefix (2,3,5,7,11,19,29) has six earlier wall ones and right edge (29,10,2,2,0,0,1). Here S=44, but appending 31 gives height 3 below S+1. The prefix skips primes. The failed suffix inequality is visible before appending 31.

## What one more off-wall read buys

[The large-endpoint precision ceiling](https://github.com/eliottcassidy2000/math/blob/d9ab1a8282760ef98cebf42742ae03ef52e50d26/research/gilbreath-first-hit-endpoint-lift-sharp-dyadic-precision.md) uses the signed differences of the authentic right edge. Combine it with the reset interval to control *all* candidate endpoints, not only large ones. If q≡p_d mod 8 and a chosen authentic right-edge step has negative signed difference with magnitude 2 mod 4, then at that same position every q>S+1 has the opposite residue mod 8: its entire new right edge uses only subtraction, and the authentic earlier negative folds can only shift the current predicted residue if their own sign flips contribute 4 mod 8. Choose the **first** such marked step, provided no earlier negative fold has odd magnitude. Earlier signed differences on the off-wall right edge are even, so any earlier negative nonmark has magnitude 0 mod 4 and contributes zero mod 8. This proves the one-read test before any later sign uncertainty. The reset interval handles q≤S+1 without needing that read.

For every dyadic d=8,…,16384 the actual prefix admits such a first off-wall position. The tuple lists append depth, reference endpoint, S, reference even parent of the apex, and first separating row:

    (8,23,26,2,7), (16,59,66,2,3), (32,137,188,2,13),
    (64,313,398,0,2), (128,727,858,2,2), (256,1621,1888,2,6),
    (512,3673,4236,2,2), (1024,8167,9238,2,3),
    (2048,17881,19934,0,10), (4096,38891,42976,0,12),
    (8192,84047,92224,0,7), (16384,180511,197074,2,4).

With only mod 4, depth 8 has an explicit prime-valued rival even when **every earlier prime is authentic and kept**: replace 23 with 31. All array entries agree mod 4, and the leading wall has seven ones followed by 5. If a common endpoint residue is also required at primes 3,5,7, replace 23 by 443 (same residue mod 420) to get height 417. These tapes skip primes; a wheel checking the named sites is not the same as a certificate that the omitted sites are composite. The endpoint 31 already matches 23 mod 8, but fails the additional row-7 read. So does q=47 (height 21). The endpoint 443 fails the mod-8 endpoint match itself; any alternative q congruent to 23 mod 840 also has to pass, and fails, the row-7 read if it raises the height. Depths 2 and 4 have no backwards signed step and remain blind to large endpoint replacements at every fixed congruence precision.

The [curried Pascal defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the useful inversion theme: retaining the whole backwards interval is stronger than counting one formal preimage. Here parity controls the interval's lattice spacing, while the observed suffix weights fill it.

## Exact replay

```js
const n=250000,C=new Uint8Array(n);
for(let p=2;p*p<n;p++)if(!C[p])for(let q=p*p;q<n;q+=p)C[q]=1;
const P=[];for(let p=2;p<n;p++)if(!C[p])P.push(p);
const R=new Int32Array(P.length),T=new Int32Array(P.length),info=[];
R[0]=2;
for(let d=1;d<P.length;d++){
 T[0]=P[d];let mark=0;
 for(let j=1;j<=d;j++){
  T[j]=Math.abs(T[j-1]-R[j-1]);
  if(!mark&&j<d&&T[j-1]<R[j-1]&&T[j]%4===2)mark=j;
 }
 if(T[d]!==1)throw Error("wall at "+d);
 if(d>=2){
  let U=1;
  for(let i=d-1;i>=1;i--){
   if(R[i]>U)throw Error("suffix at "+d+","+i);
   U+=R[i];
  }
  const S=U+R[0]-1;
  if(P[d]>S+1)throw Error("endpoint at "+d);
  if(d>=8&&!(d&(d-1))){
   if(!mark)throw Error("missing mark");
   info.push([d,P[d],S,T[d-1],mark]);
  }
 }
 R.set(T.subarray(0,d+1));
}
if(P.length!==22044||P.at(-1)!==249989||
 info.map(z=>z[4]).join()!=="7,3,13,2,2,6,2,3,10,12,7,4")throw Error("census");
```

The experiment checks one exact prefix family and gives a concrete next proof obligation: establish suffix completeness and S≥p_d−1 from consecutive-prime arithmetic, or locate the earliest genuine deficit and analyze it. Matching endpoint residues, even with many wheels, cannot replace that task.
