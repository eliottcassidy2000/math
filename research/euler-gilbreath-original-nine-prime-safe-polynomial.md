# Exact prime-local safety polynomial of the full original nine-tape crown

For the [nine actual crown tapes](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md), take uniform additive root phases modulo an odd prime p, with one row phase fixed to zero to remove the gauge. The exact number of retained-site-safe charts for every **p≥127** is

    p⁵ − 99p⁴ + 4356p³ − 108749p² + 1554559p − 10393458.

This gives relative safety 1+3055/p³+O(p⁻⁴) versus nine independent uniform roots. It extends the [shortest-cycle law](https://github.com/eliottcassidy2000/math/blob/82f913c37902b653b2535ff2fa6f74be5311ea89/research/shannon-prime-safe-additive-chart-shortest-cycle-correlation.md) and the [seven-edge centered interaction](https://github.com/eliottcassidy2000/math/blob/0904fa9f7e48050543839942954d3ce3aad05074/research/gilbreath-prime-local-centered-cycle-moments-negative-theta.md) to the entire 3×3 board, with all coefficients.

## Inclusion–exclusion over the named graph

Divide every retained offset by two, which is an invertible phase rescaling. All forbidden values are now integers from 0 to 39. For an edge subset E of the phase graph K3,3, choose a spanning forest T in E. A compatible assignment of forbidden values to E is determined by its choices on T. Propagate vertex phases along T starting at zero in each component. Accept exactly if the resulting signed difference at each remaining edge belongs to its forbidden list. For p≥127 it suffices to test integer equality: every simple cycle has at most six edges and its alternating sum has magnitude at most 3·39=117. This covers every fundamental cycle. If E has incidence rank r and there are N accepted forbidden assignments, it therefore contributes (−1)^|E| N p^(5−r) by inclusion–exclusion.

The coefficient of p² differs from the independent expansion by 108749 subtracted from binom(9,3)·11³, namely 84·1331−108749 = 3055. Thus the relative leading coefficient is **3055**, obtained by division of the full polynomial by p⁵(1−11/p)^9. (The p⁴ and p³ terms agree with independence.)

## Exact replay

```js
const A=['3263','3245','3623'].flatMap(a=>['453436','615436','633436'].map(b=>{
 let x=0;return [0,...Array.from(a+b,d=>x+=+d)];}));
const coef=Array(6).fill(0);
function count(E){
 let p=[0,1,2,3,4,5],go=x=>p[x]===x?x:go(p[x]), T=[],K=[];
 for(let e of E){let i=e/3|0,j=3+e%3,a=go(i),b=go(j);if(a===b)K.push(e);else{p[a]=b;T.push(e);}}
 let r=T.length;if(!K.length)return [r,11**r];
 let n=0,v=Array(6).fill(0),G=Array.from({length:6},()=>[]),ord=[],seen=new Set(),H=[];
 T.forEach((e,k)=>{let i=e/3|0,j=3+e%3;G[i].push([j,k,1]);G[j].push([i,k,-1]);});
 for(let i=0;i<6;i++)if(!seen.has(i)){let Q=[i];seen.add(i);for(let x of Q)for(let [y,k,s] of G[x])if(!seen.has(y)){seen.add(y);Q.push(y);ord.push([x,y,k,s]);}}
 K=K.map(e=>[e/3|0,3+e%3,new Set(A[e])]);
 function sub(k){if(k===r){for(let [x,y,j,s] of ord)v[y]=v[x]+s*H[j];
   if(K.every(([x,y,D])=>D.has(v[y]-v[x])))n++;return;}
  for(let h of A[T[k]]){H[k]=h;sub(k+1);}
 }
 sub(0);return [r,n];
}
for(let m=0;m<512;m++){let E=A.map((_,i)=>i).filter(i=>m>>i&1);
 let [r,n]=count(E);coef[5-r]+=E.length%2?-n:n;}
if(coef.join()!=='-10393458,1554559,-108749,4356,-99,1')
 throw Error('polynomial');
```

For an independent direct check at p=127 the polynomial gives 14,639,829,210. This is a local phase law, not a claim about simultaneous primality or integer placement.
