# A certified 1.3324 exact first-hit growth rate

This raises [the 1.33 inverse-tree bound](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md) to 3331/2500. With [constant-loss transfer](euler-collatz-first-hit-constant-multiplicity-transfer.md), every fixed congruence class contains Ω_C((3331/2500)^H) distinct positive starts whose first hit of 1 is exactly H, for all sufficiently large H. Computation verifies the local weight certificate, not Collatz.

The code checks the weighted branching inequality for all 39,366 unit lifts of the 13,122 types mod 3^9. It only uses inverse exponents 1,…,48. Every start in the inverse tree of 5 is distinct, the weighted antichain gives the lower bound, and the equal-time inverse repair uses the remaining time to reach the prescribed first-hit fiber. The period-lift check matters: using one representative instead of all three would not certify the integer tree. Both the row evaluations and final check are exact BigInt.

```js
const mod=19683, M=3*mod, cut=48, p=3331n, q=2500n;
const U=Array.from({length:mod},(_,i)=>i).filter(i=>i%3!==0);
const I=new Int32Array(mod);
U.forEach((x,i)=>I[x]=i);
const cost=Array.from({length:cut+1},(_,m)=>p**BigInt(cut-m)*q**BigInt(m));
const R=U.map(a=>[0,1,2].map(e=>{
  let z=a+e*mod;
  const out=[];
  for(let m=1;m<=cut;m++){
    z=2*z%M;
    if(z%3===1 && ((z-1)/3)%3) out.push([cost[m],I[(z-1)/3]]);
  }
  return out;
}));
let W=U.map(()=>1000000000n);
const read=()=>R.map(rr=>rr
  .map(row=>row.reduce((sum,[c,j])=>sum+c*W[j],0n))
  .reduce((a,b)=>a<b?a:b));
for(let step=0;step<48;step++){
  const v=read(), z=v.reduce((sum,x)=>sum+x,0n);
  W=v.map(x=>x*BigInt(U.length)*1000000000n/z);
}
if(W.some(x=>x<=0n) ||
   read().some((v,i)=>v<W[i]*cost[0])) throw Error("certificate");
console.log({types:U.length,lifts:3*U.length});
```
