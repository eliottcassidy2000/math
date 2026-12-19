# Balanced projective prefix frames first fail globally at six columns

The [projective prefix energy theorem](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) optimizes every local pair-valuation tail with one frame per prime, and finitely many primes can be patched if extra primes are allowed. Demand instead a **single primitive integral frame optimal at all primes and all precision levels**, with no unmarked determinant factors. Such a frame exists for N=2,3,4,5; no such frame exists for N=6,7,8,9,10.

## Why a finite search is exact

At level k the number of available projective classes is L=(p+1)p^(k−1). Writing N=qL+r, the optimum number of equal-prefix pairs is L·binom(q,2)+r q. Thus all determinants in a putative simultaneous minimizer are bounded, and their prime factors and exponents are limited to the levels where L<N. Moreover, for the checked N the sum over primes of the first-level pair counts is strictly smaller than binom(N,2). So at least one named pair has determinant ±1, since at least one pair occurs in none of the first-level collision sets. Move that pair to e₁,e₂ by one integral unimodular change. Any remaining primitive vector then has both coordinates nonzero, and the absolute value of each coordinate belongs to the finite allowed determinant list, by pairing with e₁ or e₂. Up to flipping the sign of the vector, take its first coordinate positive.

Enumerate only combinations of these vectors, discard any pair whose determinant is outside the list, and discard any partial tail count exceeding its target. At full size exact equality of every tail is mandatory. This certifies absence with no bound imposed on the original integral representatives. For N=5, one solution is e₁,e₂,(1,−1),(1,1),(1,−2); its only nonunit determinants in absolute value are 2,2,3. Removing the last direction gives a four-column optimum, and removing (1,1) too gives a three-column optimum.

For N=6 the determinant list is already just {1,2,3,6}; the required first-level pair counts are three at p=2 and two at p=3, and there are no deeper collisions. The replay also checks the next four orders. No conclusion for all larger N is claimed. This is an obstruction to global attainment of *every local pair-energy optimum*, not to finite-set CRT or to the proposed absolute-shtuka height estimate.

```js

function solve(N){
 const primes=Array.from({length:N-1},(_,i)=>i+2).filter(p=>p<=N-2&& Array.from({length:p-2},(_,i)=>i+2).every(d=>p%d));
 const rules=primes.map(p=>{let z=[];for(let L=p+1;L<N;L*=p){const q=Math.floor(N/L),r=N%L;z.push(L*q*(q-1)/2+r*q);}return [p,z];});
 const Ds=[1];for(const [p,v] of rules){let T=[...Ds];for(let k=1;k<=v.length;k++)for(const a of T)Ds.push(a*p**k);}
 const safe=rules.reduce((s,[p,v])=>s+v[0],0)<N*(N-1)/2;
 if(!safe||Ds.some(x=>x>1e6))return [N,"skip"];
 const cand=[];let gcd=(a,b)=>b?gcd(b,a%b):a;
 for(const x of Ds)for(const y of Ds)if(gcd(x,y)===1)for(const s of [-1,1])cand.push([x,s*y]);
 const set=new Set(Ds),D=rules.map(([p,v])=>v.map(()=>0)),prev=[[1,0],[0,1]];let calls=0;
 function f(i){
  if(prev.length===N){if(!D.every((a,j)=>a.every((x,k)=>x===rules[j][1][k])))return null;return [...prev];}
  for(let j=i;j<cand.length;j++){
   calls++;const [x,y]=cand[j], vv=prev.map(([a,b])=>Math.abs(a*y-b*x));
   if(vv.some(v=>!set.has(v)))continue;
   const E=rules.map(([p,z])=>z.map((_,k)=>vv.filter(v=>v%p**(k+1)===0).length));
   if(E.some((a,j)=>a.some((x,k)=>x+D[j][k]>rules[j][1][k])))continue;
   E.forEach((a,j)=>a.forEach((x,k)=>D[j][k]+=x));prev.push(cand[j]);const res=f(j+1);if(res)return res;prev.pop();E.forEach((a,j)=>a.forEach((x,k)=>D[j][k]-=x));
  }return null;
 }
 return [N,rules,Ds.length,f(0),calls];
}

for(let n=2;n<=10;n++){
 const R=solve(n);
 if(R[1]==="skip" || Boolean(R[3])!==(n<=5))throw [n,R];
 console.log(R);
}
```
