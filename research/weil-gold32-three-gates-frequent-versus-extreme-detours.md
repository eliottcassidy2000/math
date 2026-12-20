# Three gates: the best no-detour probability conflicts with the best extreme tail

In the [independent Gold-32 bridge-face model](https://github.com/eliottcassidy2000/math/blob/8042f81e8335a8271ec3a4d44e148a46a1609c23/research/hadamard-gold32-two-gate-face-stochastic-dominance.md), two surviving gates have an antipodal design that minimizes every detour tail. **With exactly three distinct gates this stops at m=3**. In every dimension m≥3, no three-gate design minimizes all detour tails.

The unique design type maximizing the chance of no detour uses no constant column and splits the minority-gate columns as evenly as possible among the three gates. Its largest possible half-detour is floor(2m/3). The smallest achievable worst half-detour is floor(m/2), attainable using an antipodal pair and a third gate. At m=4 the two maxima agree, but the no-detour optimum still has a larger upper tail: at half-detour two it gives 7/256 rather than 3/256. Here half-detour equals Hamming distance of the nearest gate to the face.

## Exact chance of no detour

Per coordinate the target face is free with probability 1/2, fixed to either bit with probability 1/4. Let alpha=3/4, beta=1/2. Each of the three gates is compatible with probability alpha^m. Up to column flips and reordering gate labels, a column is constant or singles out a minority gate. Let a,b,c be the minority counts and r=a+b+c. Inclusion–exclusion gives the probability of *not* being compatible with any gate:

    1 − 3 alpha^m + alpha^(m−r) beta^r · [(alpha/beta)^a+(alpha/beta)^b+(alpha/beta)^c−1].

For fixed r, discrete convexity of the exponential makes the balanced partition optimal. A constant coordinate can be changed to any nonconstant one without making half-detour worse in stochastic order: condition on the three distances from all other coordinates. The minimum increases with probability 1/4 only if their nearest set lies on one side of the new split, otherwise it does not increase. Before splitting a constant coordinate it increases with probability 1/4. The improvement in the no-detour event is strict because all other coordinates can be free. Thus a probability-of-no-detour optimizer has r=m, and a,b,c differ by at most one.

## Extreme tail

The maximum over faces is the maximum over fully fixed points: filling free coordinates can only increase all three distances. For the balanced design choose the minority bit in every coordinate. This gives minimum distance m−max(a,b,c)=floor(2m/3); no point can exceed that minimum because each coordinate contributes at most two to the sum of the three distances.

To lower-bound the worst point of *any* three-gate design, put all constant coordinates against the gates. In each minority type, on half the coordinates choose the minority bit, on the others its opposite; if the type size is odd choose the minority on the extra coordinate. Relative to the common baseline r/2, the odd types contribute +/- one half, negative only at their own gate. With at most one odd type the minimum is at least floor(r/2); if two are odd it is at least r/2; if all three are odd every gate gains one half. Adding the constant coordinates gives at least floor(m/2). This is sharp: with two antipodal gates alone, one is within floor(m/2) of every point. The third cannot worsen it.

For m=3 or m≥5 this gives a strict conflict between the two objectives. At m=4 balanced (1,1,2) yields exact distance counts (175,74,7) out of 256, compared with (165,88,3) for (0,1,3), which contains an antipodal pair. At m=3 the corresponding counts are (53,10,1) and (51,13,0).

The [two-bridge law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) supplies the marked face, [atlas B03](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests separating the zero threshold from completed detours, and [the repeated-pair guard threshold](https://github.com/eliottcassidy2000/math/blob/56c6abe83876805babf1c2b1402de02b7494fbb9/research/weil-gilbreath-repeated-pair-distance-four-k-minus-two.md) provides a distinct example where a local square test does not control the extreme tail. This is an independent-bit bridge model, not a claim that new higher-dimensional Gold-32 registers have been realized.

```js
const R=(()=>{
function laws(m,a,b,c,g=0){
 let d=new Map([[0,1]]),mult=m+1,bases=[1,mult,mult*mult],sum=bases.reduce((a,b)=>a+b,0);
 for(const [n,j] of [[g,-1],[a,0],[b,1],[c,2]])for(let h=0;h<n;h++){
  const E=new Map(),x=j<0?0:bases[j],y=sum-x;
  for(const [t,v]of d){E.set(t,(E.get(t)||0)+2*v);E.set(t+x,(E.get(t+x)||0)+v);E.set(t+y,(E.get(t+y)||0)+v);}d=E;
 }
 const R=Array(m+1).fill(0);for(const [t,v] of d){const min=Math.min(t%mult,Math.floor(t/mult)%mult,Math.floor(t/mult**2));R[min]+=v;}
 if(R.reduce((a,b)=>a+b)!==4**m)throw Error("mass");return R;
}
function verify(m){
 const A=[Math.floor(m/3),Math.floor((m+1)/3),Math.floor((m+2)/3)],R=laws(m,...A);
 let n=0,viol=null, tie=[];for(let a=0;a<=m;a++)for(let b=a;a+b<=m;b++)for(let c=b;a+b+c<=m;c++){
  if(b+c===0||a+b===0)continue;
  const r=laws(m,a,b,c,m-a-b-c);n++;let d=0,t=0;for(let i=0;i<=m;i++){d+=R[i]-r[i];if(d<0&&viol===null)viol={a,b,c,i,R,r};if(d===0)t++;}
  if(t===m+1)tie.push([a,b,c]);
 }
 return {m,n,R,tie,viol};
}
return Array.from({length:15},(_,i)=>verify(i+2));
})();
if(String(R[1].R.slice(0,3))!=="53,10,1"||String(R[2].R.slice(0,3))!=="175,74,7"||
   R.slice(1).some(x=>!x.viol||x.tie.length!==1))throw Error("gate replay");
console.log(R);
```
