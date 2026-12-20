# Independent erasures also favor the minimum-cutoff guard banks

For each of the six [actual prime guard windows](https://github.com/eliottcassidy2000/math/blob/f304de9f7c9def888cc4cb07d2cdc9815cf68cc1/research/weil-gilbreath-two-erasure-one-waiver-minimum-period.md), erase each selected prime reporter independently with probability p. Consider failure to certify at least all but one skipped odd site. In every window where the minimum-period and minimum-cutoff choices differ, the minimum-cutoff bank has **strictly lower failure probability at every 0<p<1**. This is not automatic from the previous [fixed-size erasure result](https://github.com/eliottcassidy2000/math/blob/6e759570ef27ba17439a23c727c413a97cbcdc56/research/weil-gilbreath-fixed-start-pareto-random-erasure-comparison.md), because the bank sizes differ and the same Bernoulli rate erases more reports on average from the larger bank.

## Common-size coefficient certificate

Let A and B denote the smaller minimum-period bank and the larger minimum-cutoff bank, of sizes n and N. Pad A with N−n dummy reports that affect no hole. In a Bernoulli experiment the dummies disappear from its marginal failure probability, while now both experiments have the same total number of trials. If f_A(j) counts the failed j-erasure choices of A and f_B(r) similarly, the coefficient difference at common size r is

    D_r = Σ_j binom(N−n,r−j) f_A(j) − f_B(r).

The probability difference is exactly Σ_r D_r p^r(1−p)^(N−r), without any approximation. The shared-prime loss polynomial from the earlier note computes each f exactly. All D_r are nonnegative, and the positive coefficient indices are contiguous in these three windows:

| Actual start | Positive indices | First D_r | Last D_r | Orders of vanishing at p=0 and p=1 |
|---:|---:|---:|---:|---:|
| 4771759919 | 3–35 | 64 | 80 | 3, 10 |
| 1311466727 | 3–32 | 73 | 304 | 3, 10 |
| 5658477233 | 3–22 | 24 | 80 | 3, 8 |

For example, at 4771759919 the probability gap is 64p³+O(p⁴) as p→0, and 80(1−p)^10+O((1−p)^11) as p→1. The other three windows choose the same bank for both objectives, giving identical distributions. The comparison is between these fixed divisor certificates, not global optimization of random failure nor a prime-run estimate.

The [fixed-window failure-law factorization](https://github.com/eliottcassidy2000/math/blob/3848e779aa2b324808df774bb2dab6b3b27d36da/research/lagrange-gilbreath-fixed-window-exact-erasure-laws-and-cutoffs.md) preserves the named shared masks; [named thinning versus a census](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md) motivates matching the sampling frame; [the atlas reserve distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes dummy positions that align budgets from genuine independently failing reports.

```js
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,H,Q};
}
const data=A.map(x=>frontier(...x)), banks=[{"P":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,67,71,89,193,331,383,389,439,587,1129,1481,2659,10663,42839,1174273,5132497,14735233,152264083,152264089,152264093]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,67,71,89,193,331,383,389,439,587,1129,1481,2659,10663,42839,1174273,5132497,14735233,152264083,152264089,152264093]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,37,41,43,59,61,71,89,103,127,163,179,193,239,337,587,607,1103,1787,2687,11717,39409,251145259,433796357,681679997,954351991,1590586663]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,37,41,43,47,59,61,71,89,103,127,163,179,193,239,337,587,607,761,1019,1103,1787,1879,2687,5501,11717,39409,40361,829727,1775869,8885959,15442589,227226667,251145259,433796357,681679997,954351991]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,67,71,73,83,103,113,127,197,271,509,677,829,1201,4229,5521,8111,11027,34319,35069,198469,334177,1768607,17221591,20380268327,65669753497,84432540211,84432540217]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,67,71,73,83,103,113,127,197,271,509,677,829,1201,4229,5521,8111,11027,34319,35069,198469,334177,1768607,17221591,20380268327,65669753497,84432540211,84432540217]}},{"P":{"curr":[3,5,7,11,13,17,19,29,31,37,41,47,59,61,67,109,113,131,223,229,269,421,1201,1231,2693,3407,4093,320417,486991,52458671,145718527]},"Pc":{"curr":[3,5,7,11,13,17,19,29,31,37,41,43,47,59,61,67,71,83,109,113,131,173,223,229,269,277,421,1097,1109,1201,1231,2693,3407,4093,128311,320417,486991,4875341,5024777,33627353,52458671,62450797]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,41,67,97,199,239,419,787,887,1987,2707,17839,317197,2847749,7189933,808353899,1131695447]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,31,41,67,97,107,179,199,239,419,787,887,1987,2707,5927,17839,317197,2847749,7189933,39023981,138011641,808353899]}},{"P":{"curr":[3,5,7,11,13,17,19,23,29,41,47,53,577,5297,6011,25759,53629,75227,156619,671161,82333649,212334149,448260979,806869757,1344782927]},"Pc":{"curr":[3,5,7,11,13,17,19,23,29,41,47,53,577,5297,6011,25759,53629,75227,156619,671161,82333649,212334149,448260979,806869757,1344782927]}}];
const R=(()=>{

const C=Array.from({length:80},(_,n)=>{let a=[1n];for(let j=1;j<=n;j++)a.push(a[j-1]*BigInt(n-j+1)/BigInt(j));return a;});
function lossLaw(Q,B){
 const count=new Map(B.map(p=>[p,Q.filter(L=>L.includes(p)).length]));
 const shared=B.filter(p=>count.get(p)>1),S=new Map(shared.map((p,i)=>[p,1<<i]));
 const H=Q.map(L=>{let m=0,k=0;for(const p of L)if(count.has(p)){if(S.has(p))m|=S.get(p);else k++;}return {m,k};});
 const n=B.length,U=Array(n+1).fill(0n),V=U.slice();
 for(let m=0;m<2**shared.length;m++){
  let e=0;for(let x=m;x;x&=x-1)e++;
  let A=[1n],D=[0n];
  for(const {m:z,k} of H){
   const can=(z&~m)===0,X=Array(A.length+k).fill(0n),Y=X.slice();
   for(let i=0;i<A.length;i++)for(let j=0;j<=k;j++){
    if(can&&j===k)Y[i+j]+=A[i];else{X[i+j]+=A[i]*C[k][j];Y[i+j]+=D[i]*C[k][j];}
   }
   A=X;D=Y;
  }
  for(let i=0;i<A.length;i++){U[i+e]+=A[i];V[i+e]+=D[i];}
 }
 return {n,U,V};
}
return data.map((q,i)=>{
 const bank=banks[i];const a=lossLaw(q.Q,bank.P.curr),b=lossLaw(q.Q,bank.Pc.curr);
 const sep=[[],[],[]];for(let r=0;r<=a.n;r++){
  const F=(C[a.n][r]-a.U[r]-a.V[r])*C[b.n][r]-(C[b.n][r]-b.U[r]-b.V[r])*C[a.n][r];
  sep[F<0n?0:F>0n?2:1].push(r);
 }
 return {n:q.n,sep,laws:[a,b].map(t=>({n:t.n,U:t.U.map(String),V:t.V.map(String)}))};
});
})();
const choose=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
const T=R.map(({n,laws:[a,b]})=>{
 const P=[];
 for(let r=0;r<=b.n;r++){
  let lhs=0n;for(let j=0;j<=a.n;j++)lhs+=choose(b.n-a.n,r-j)*(choose(a.n,j)-BigInt(a.U[j])-BigInt(a.V[j]));
  const d=lhs-choose(b.n,r)+BigInt(b.U[r])+BigInt(b.V[r]);if(d<0n)throw Error("wrong sign");
  if(d>0n)P.push([r,String(d)]);
 }
 if(P.some(([r],i)=>r!==P[0][0]+i))throw Error("gap");
 return P.length?[n,P[0],P.at(-1)]:null;
}).filter(Boolean);
if(JSON.stringify(T)!==JSON.stringify([[4771759919,[3,"64"],[35,"80"]],[1311466727,[3,"73"],[32,"304"]],[5658477233,[3,"24"],[22,"80"]]]))throw Error(T);
console.log(T);
```
