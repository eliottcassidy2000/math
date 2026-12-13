# Odd biased guarded XOR need not be best at the closest split

The [finite split theorem](https://github.com/eliottcassidy2000/math/commit/4f5c28076c4edc59a6a5e5eadf38eae742615122) proves balanced banks uniquely optimal for even N at every interior bias, and for odd N at fair bias. For **biased odd** banks this is false. At p=1/(1+sqrt(3)), the smallest odd size at that bias with a strictly better split than the nearest halves is **23**. The exact optimal split at size 23 is **10+13**, not 11+12.

Write q=1−p, A=p²+q², and q/p=sqrt(3). Since the rule is fair at every bias, its minimal rejection is the coefficient l¹ norm of (q−pz)^(N−r)(q+pz)^r. Divide this norm by p^N. Each coefficient is an integer times a power of sqrt(3), so the entire norm is a+b sqrt(3) with integer a,b. At N=23:
```
nearest halves:  4194304 + 4194304 sqrt(3)
split 10 + 13:   8388922 + 1771470 sqrt(3).
```
The second is strictly smaller (subtract and square the opposite-sign terms). The replay below checks all odd N≤23 and all splits exactly in Z[sqrt(3)].

This is not just a single finite counterexample. For N=2m+3, the split m+(m+3) has signed polynomial (q²−p² z²)^m(q+pz)^3. Since arg(q+ip)=π/6, the cubic factor is purely imaginary at i. The [fixed-difference sharp prefactor](https://github.com/eliottcassidy2000/math/commit/9319db829492a728e28326cc1bb4b709a951e7fe) gives rejection asymptotic to A^(m+3/2), whereas the closest split has exact rejection A^(m+1). The ratio tends to sqrt(A)<1. Thus the odd counterexample persists for every sufficiently large odd N at this bias. The mechanism is the rotated cubic in the coefficient norm, not the parity-floor exponent or an online effect.

```js
function sign(a,b){
 if(a>=0n&&b>=0n)return a||b?1:0;
 if(a<=0n&&b<=0n)return -1;
 const d=a*a-3n*b*b;
 return a>0n?(d>0n?1:-1):(d>0n?-1:1);
}
for(let N=1;N<=23;N+=2){
 let best=null,ranks=[];
 for(let r=0;r<=N;r++){
  let c=[1n];
  for(let j=0;j<N;j++){const d=[...c,0n];for(let i=0;i<c.length;i++)d[i+1]+=(j<r?1n:-1n)*c[i];c=d;}
  let a=0n,b=0n;
  for(let i=0;i<c.length;i++){
   const v=(c[i]<0n?-c[i]:c[i])*3n**BigInt((N-i)>>1);
   if((N-i)%2)b+=v;else a+=v;
  }
  const s=best===null?-1:sign(a-best[0],b-best[1]);
  if(s<0){best=[a,b];ranks=[r];}else if(!s)ranks.push(r);
 }
 const expected=N===23?'10,13':[(N-1)/2,(N+1)/2].join();
 if(ranks.join()!==expected)throw Error(JSON.stringify([N,ranks]));
 if(N===23&&best.map(String).join()!=='8388922,1771470')throw Error('norm');
}
```
