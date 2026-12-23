# All-lane first-excess classification in bases 9 through 20

2026-12-23. The decimal convex local repair theorem (60ad3b0bd8c6349425c94723cd2b7ef8e79d8190) extends to twelve entire radix families. For m=2b-1, b=9,...,20, all noncentral targets have strictly better replacements, for every r>=2. Together with the all-r central polymer theorem (5c3d29c288bc6f733b9584b4cc4db4102c66c44b), this gives exactly the alternating (odd r) or one-defect (even r) maximizing central words at the first-excess fold for each of these bases.

The proof is exactly the previous seam argument, in radix b. The five carry states [-2,2] are invariant for normal digits, and primary outputs are unique since 5<b. Reflected seam complement uses m−d rather than 19−d, so two-digit pair sums D range from −1 through 2b²+b−1. Let f(s) be the weighted two-digit convolution and P_D(c,e)=f(D+b²e−c). The primary pair sums are b²−1,b²,b²+b−1,b²+b. For each forbidden D, search for two replacement sums X,Y in [-2b²,4b²] with a primary pair, and a weight w such that wP_X+(W−w)P_Y≥(W+1)P_D entrywise for W=16b². This is a uniform finite certificate, independent of the exterior length. The exact results:
- radix 6: 44/48 certified; remaining D = 9,32,45,68
- radix 7: 68/75 certified; remaining D = 3,10,45,52,59,94,101
- radix 8: 96/106 certified; remaining D = 3,4,11,60,67,68,75,124,131,132
- radix 9: 141/141 certified (all)
- radix 10: 180/180 certified (all)
- radix 11: 223/223 certified (all)
- radix 12: 270/270 certified (all)
- radix 13: 321/321 certified (all)
- radix 14: 376/376 certified (all)
- radix 15: 435/435 certified (all)
- radix 16: 498/498 certified (all)
- radix 17: 565/565 certified (all)
- radix 18: 636/636 certified (all)
- radix 19: 711/711 certified (all)
- radix 20: 790/790 certified (all)
The failures for b=6,7,8 are only failures of this two-replacement local test, not competing maximal words. No unrestricted claim in b is made.

Replay, exact arithmetic:
```js
function run(b){
 let m=2*b-1,bin=[1n];
 for(let i=1;i<=m;i++)bin.push(bin[i-1]*BigInt(m-i+1)/BigInt(i));
 let f=Array(m*(b+1)+1).fill(0n);
 for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)f[i+b*j]+=bin[i]*bin[j];
 const bb=b*b,P=D=>Array.from({length:25},(_,i)=>f[D+bb*(Math.floor(i/5)-2)-(i%5-2)]||0n),
 primary=D=>Array.from({length:25},(_,i)=>D+bb*(Math.floor(i/5)-2)-(i%5-2)).some(x=>[bb-1,bb,bb+b-1,bb+b].includes(x));
 const v=Array.from({length:6*bb+1},(_,i)=>i-2*bb).filter(primary).map(d=>[d,P(d)]);
 const W=BigInt(16*b*b),failed=[];let count=0;
 for(let D=-1;D<=2*bb+b-1;D++)if(!primary(D)){
  count++;let A=P(D),best=null;
  for(let i=0;i<v.length&&!best;i++)for(let j=i;j<v.length&&!best;j++){
   let lo=0n,hi=W;
   for(let k=0;k<25;k++){
    let p=v[i][1][k]-v[j][1][k],q=A[k]*(W+1n)-W*v[j][1][k];
    if(p>0n){if(q>0n){let l=(q+p-1n)/p;if(l>lo)lo=l}}
    else if(p<0n){if(q>0n){lo=W+1n;break}let h=(-q)/(-p);if(h<hi)hi=h}
    else if(q>0n){lo=W+1n;break}
   }
   if(lo<=hi)best=[v[i][0],v[j][0],lo]
  }
  if(!best)failed.push(D);
  else {
   const [x,y,w]=best,p=P(x),q=P(y);
   if(A.some((z,k)=>w*p[k]+(W-w)*q[k]<(W+1n)*z))throw Error("replay");
  }
 }
 return {b,count,failed}
}
for(let b=6;b<=20;b++){const r=run(b);if(b>=9&&r.failed.length)throw Error("radix "+b);console.log(r)}
```

This turns the previous cutoff on lane count into a bounded bank on *radix* and exhibits the 9 threshold for this specific certificate. The five-state matrix gluing analogy is literal: local comparisons dominate every nonnegative exterior functional, and need not choose the best replacement in a common global frame. Unlike an unrestricted absolute-shtuka positivity conjecture, the interface here is finite and every entry is certified. The natural next target is an analytic inequality in b for the convex repair, or a three-position repair for the remaining low-radix cases. This is a theorem about alternating repunit fiber maxima, not pi's digit distribution.
