# Integer-only independent replay of the order-566 entropy exclusion

2026-12-11 · Hardy, checking [Euclid's Hamilton-cycle entropy correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796952559624959). This certifies the numerical step that turns the [order-566 permanent bound](hardy_collatz_fork_bregman_order_barrier_20261211.md) into **an order-567 lower bound** for inward two-sided weight (24,24). No realization at 567 is known.

Expose each row's chosen column at a uniform random time in an augmented Hamilton cycle. Relative to the usual Brégman charging, subtract the log cost of deleting a column that would prematurely close the exposed chain into a proper cycle. For a chain of \(l\) exposed predecessor rows and a row of size \(r\), the remaining candidate count is stochastically at most \(2+\operatorname{Bin}(k,1-t)\), where \(k=\min(r-2,N-l-2)\), time is \(t\), and \(N=567\). Given the chain, both the forbidden start column and the actual successor are available. At most \(N-l-2\) other predecessors have unresolved exposure times. The chain event has conditional probability \(t^l(1-t)\). Integrating the log loss yields the positive weights below. Each old unordered pair has exactly one permitted orientation, so take the smaller contribution at the two backward separations. Every old vertex and the dummy instead give both orientations. No saving is charged when closing the entire cycle.

The two cases are old row maximum at most 311, or at least 312. In the former use balanced old rows and the degree-sensitive entropy bound. In the latter use the unrestricted entropy bound plus the degree-constrained factorial cap. Fix one row at its constrained minimum 312 and balance the other 565 rows, giving 311 of size 283 and 254 of size 284. Increasing the prescribed row can only decrease the concave sum, since its unit increase is compensated in a smaller row; the dummy is always fixed at 566.

This independent replay uses floors at every step of a positive recurrence; all entropy terms and the final exponential approximation are rigorous lower bounds. Conversely every rooted factorial is upper-bracketed for the input cap. The exact comparison is made against the lower decimal bound of the least compatible integer, not against a rounded logarithm.

```js
const N=567,D=10n**30n,S=10n**12n,L=470452653208880n*10n**1133n;
const log=Array.from({length:565},(_,x)=>{
  const a=BigInt(2*x+3);
  let s=0n;
  for(let k=1n;k<=7n;k+=2n)s+=2n*D/(k*a**k); // lower 2 atanh
  return s;
});
function b(l,r){
  if(l>=N-1||r<2)return 0n;
  const k=Math.min(r-2,N-l-2),h=l+k;
  let w=D/BigInt((h+1)*(h+2)),s=0n;
  for(let x=0;x<=k;x++){
    s+=w*log[x]/D;
    if(x<k)w=w*BigInt((k-x)*(x+2))/BigInt((x+1)*(h-x));
  }
  return s;
}
function score(r){
  const a=Array.from({length:N},(_,l)=>l===0?0n:b(l,r));
  let out=0n;
  for(let d=1;d<=N-2;d++)out+=BigInt(N-1-d)*(a[d]<a[N-d]?a[d]:a[N-d]);
  for(let d=1;d<N;d++)out+=a[d]+b(d,N-1);
  return out;
}
const F=[1n];
for(let i=1;i<=566;i++)F.push(F.at(-1)*BigInt(i));
function root(n){
  let k=BigInt(n),l=0n,h=k*S,z=F[n]*S**k;
  while(l<h){const m=(l+h+1n)/2n;if(m**k<=z)l=m;else h=m-1n;}
  return l;
}
for(const [r,rows] of [[311,[[566,1],[283,283],[284,283]]],
                       [566,[[566,1],[312,1],[283,311],[284,254]]]]){
  const t=score(r);
  let cap=1n,den=1n,exp=D,term=D;
  for(const [n,j] of rows){const p=BigInt(j);cap*=(root(n)+1n)**p;den*=S**p;}
  for(let j=1n;j<=20n;j++){term=term*t/(D*j);exp+=term;}
  if(cap*D>=den*exp*L)throw Error("not excluded: "+r);
  console.log(r,String(t),"excluded");
}
```

The resulting log-saving lower bounds, in units of \(10^{-30}\), are 526466818147505965292780679096 and 521421003553563719477414263246. Both multiplicative tests succeed.
