# A 320-fold five-move contraction for every large selector target

Use the [renewable tensor selector](https://github.com/eliottcassidy2000/math/commit/e5abc244f348841d7184f71cf8020007bd169861) and [four-axis module catalogue](https://github.com/eliottcassidy2000/math/commit/76715b5daf3179159d248ca5ddd57a94a3213a08). Compact modules need not constitute the digits of one radix. Nevertheless **every target n>=481 can be reduced by a factor of at least 320 in five physical renewable moves**, preserving the marked single-fill condition at every step.

The available multiply-add pairs are
```
(2,1) (2,2) (2,3) (3,1) (3,11) (4,1) (4,10) (5,9) (6,8) (9,5) (10,4).
```
Each costs six new axes and at most 19 new flags, including the usual unique-fill third arm. These are all literal modules in the catalogue; the arithmetic here does not use a conditional port.

## Absolute address certificate

Compose a word of five modules into n = P q + C, with q the smaller target. Track **absolute C** until composition is finished: adjoining an inner step (s,m) sends (P,C) to (Ps,C+Pm). Replacing C by its residue prematurely would lose the carry needed to continue. We only then use the residue class C mod P, retaining also the exact lower endpoint C+P to ensure q>=1.

Keep products P>=320 that divide 129600. For each of the 129600 residue classes, choose a covering word with the smallest endpoint C+P. Every class is covered; 1,221 selected words suffice. The last positive integer failing the selected endpoint test is exactly 480. The replay obtains it by rounding the endpoint down to the preceding number in the full 129600-clock class. Thus every n>=481 has q>=1 and q=(n-C)/P<=n/320, without a prime, residue, or representability exception. Within this particular five-step and modulus-divisibility certificate, raising the factor to 321 misses residue 42843.

The compiler recurses on q and then applies the five literal moves in reverse of the outer-to-inner word order. For smaller n the same catalogue (plus the three increment moves) needs at most 75 flags and 26 axes simultaneously, as verified by the finite descending recurrence in the replay. In particular, if
```
j = max(0, ceil(log_320(n/480))),
```
then there is always a boundary with at most **75+95j flags and 26+30j axes**. The axis coefficient is about 3.605 per base-two digit rather than 6 for uniform binary renewal. This is a uniform upper bound; the target-by-target catalogue optimizer may give much smaller results. It counts minimum triangle fills, not tournament Hamiltonian paths.

```js
const opts=[[2,1,15],[2,2,19],[2,3,18],[3,1,19],[3,11,19],[4,1,18],[4,10,19],[5,9,19],[6,8,19],[9,5,19],[10,4,19]];
function cover(L,k,mul){
 let V=[{p:1,t:0,w:[]}];
 for(let i=0;i<k;i++){
  let R=new Map;
  for(const {p,t,w}of V)for(const [a,b]of opts){
   const q=p*a,u=t+p*b;if(L%q)continue;
   const z=q+","+u;if(!R.has(z))R.set(z,{p:q,t:u,w:[...w,[a,b]]});
  }
  V=[...R.values()];
 }
 const W=V.filter(v=>v.p>=mul).sort((a,b)=>(a.p+a.t)-(b.p+b.t)||b.p-a.p);
 const A=new Int32Array(L).fill(-1);
 for(const [j,{p,t}] of W.entries())for(let q=t%p;q<L;q+=p)if(A[q]<0)A[q]=j;
 if(A.some(j=>j<0))return {uncovered:A.indexOf(-1),words:W.length};
 let threshold=1,maxneed=1;
 for(let n=0;n<L;n++){const {p,t}=W[A[n]],v=p+t;maxneed=Math.max(maxneed,v);const m=n+L*Math.floor((v-1-n)/L);threshold=Math.max(threshold,m+1);}
 const used=[...new Set(A)].length;
 return {threshold,maxneed,words:W.length,used,W,A};
}
const R=cover(129600,5,320),S=cover(129600,5,321);
if(R.threshold!==481||R.used!==1221||S.uncovered!==42843)throw Error('uniform cover');
opts.push([1,1,14],[1,2,12],[1,3,19]); const B=Array(481);
for(const [n,f,a]of [[1,8,4],[2,8,4],[3,6,3],[5,12,4],[4,13,4],[14,13,4]])B[n]=[f,a];
for(let n=1;n<=480;n++)for(const [s,m,f]of opts)if(n>m&&(n-m)%s===0&&B[(n-m)/s]){
const [F,A]=B[(n-m)/s],v=[F+f,A+(s===1&&m===2?5:6)];
if(!B[n]||v[0]<B[n][0]||v[0]===B[n][0]&&v[1]<B[n][1])B[n]=v;
}
if(Math.max(...B.slice(1).map(v=>v[0]))!==75||Math.max(...B.slice(1).map(v=>v[1]))!==26)throw Error('base bank');

```
