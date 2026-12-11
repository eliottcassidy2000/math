# Independent rank audit of the middle-shell Nim predictor

This checks the Catalan blind-space formula on the middle Hamming shell by direct binary elimination, without using the noncrossing-matching basis. The symbolic formula and Catalan correction agree with the replay. One early numerical value needs correcting: for d=8 and radius 3 the advantage is **2^(-86)**, not 2^(-76).

Let d=2t and observe |A|≤t−1. Index hidden sites by the complements S, |S|≤t. The quadratic polar form of each nonlinear two-bit rule has the same strict Boolean comparability pairing ([local restriction calculation](heraclitus_nim_locality_five_hidden_shell_rank_20261211.md)). Let P be its hidden square matrix, and C the visible-to-hidden block. Then P is strict comparability on the complements and C_(A,S)=1 precisely when A∩S is empty. Directly compute
```
N = # hidden,
R = rank(P),
b = N − rank([P; C]).
```
Thus b is the blind dimension inside the hidden radical. This computation tests two matrices separately: exact knowledge of b alone does not fix the prediction probability.

For each row of the table below, the same calculation restricting columns to the middle layer already gives dimension b. Thus every blind vector is supported there. The hidden quadratic vanishes on that layer's span because distinct middle-layer sets are incomparable. The visible empty set gives the all-ones row, so such vectors have even parity; the affine coefficients are constant on the middle layer by lane-permutation symmetry. Hence the affine contribution also vanishes on the blind radical for all eight rules.

A pinning of the visible bits gives nonzero quadratic bias precisely when the affine character on the hidden radical vanishes. The compatibility equations on visible bits have rank N−R−b, since the kernel on the radical is exactly the blind space. They are consistent because the fixed character vanishes on that kernel. Their probability is 2^(-(N−R−b)), and conditional on holding the absolute bias is 2^(-R/2). The advantage over a fair guess is therefore 2^(-1−N+R/2+b).

| d | N | R | b | exponent of the advantage 2^(-exponent) |
|---|---:|---:|---:|---:|
| 2 | 3 | 2 | 1 | 2 |
| 4 | 11 | 8 | 2 | 6 |
| 6 | 42 | 32 | 5 | 22 |
| 8 | 163 | 128 | 14 | 86 |
| 10 | 638 | 510 | 42 | 342 |
| 12 | 2510 | 2026 | 132 | 1366 |

In particular the hidden rank is already not the simple 2^(d−1) guess at d=10. The code also records how many independent visible constraints enter when rows are added in ascending shell order. At d=8 that ledger is 0,1,6,14; at d=12 it is 1,1,10,65,110,165. These numbers measure radical constraints, not a sufficient set of bits for recovering the sign of the conditioned bias.

## Exact replay

```js
console.log((function(){
function replay(d){
 const t=d/2,F=(1<<d)-1,masks=Array.from({length:1<<d},(_,i)=>i);
 const wt=masks.map(x=>{let v=0;while(x){x&=x-1;v++;}return v;});
 const H=masks.filter(x=>wt[x]<=t),V=masks.filter(x=>wt[x]<t).sort((a,b)=>wt[a]-wt[b]||a-b);
 const B=H.map((_,i)=>1n<<BigInt(i));
 const bit=Array(1<<d).fill(0n);H.forEach((x,i)=>{bit[x]=B[i];});
 function build(x,kind){
  let z=0n;
  if(kind===0){
    for(let u=x;;u=(u-1)&x){z|=bit[u];if(!u)break;}
    for(let u=F^x;;u=(u-1)&(F^x)){z|=bit[u|x];if(!u)break;}
    return z^bit[x];
  }
  for(let b=F^x,u=b;;u=(u-1)&b){z|=bit[u];if(!u)break;}
  return z;
 }
 const mr=H.map(x=>build(x,0)),vr=V.map(x=>build(x,1));
 function space(){
  const p=new Map();
  return {p,add(x){while(x){const d=x.toString(2).length;if(p.has(d))x^=p.get(d);else{p.set(d,x);return true;}}return false;}};
 }
 const L=space(),K=space();mr.forEach(x=>L.add(x));const R=L.p.size,by=Array(t).fill(0);
 const mid=H.reduce((y,x,i)=>wt[x]===t?y|B[i]:y,0n);
 vr.forEach((x,i)=>{if(L.add(x))by[wt[V[i]]]++;});
 [...mr,...vr].forEach(x=>K.add(x&mid));
 const blind=H.length-L.p.size,midBlind=H.reduce((s,x)=>s+(wt[x]===t),0)-K.p.size;
 if(blind!==midBlind)throw Error("middle support");
 return {d,N:H.length,R,blind,by,exponent:1+H.length-R/2-blind};
}
return [2,4,6,8,10,12].map(replay);
})());
```
