# Combine Collatz suffix-halving width with the exit-height debit

On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), all 447 listed candidate periods require **at least 44,680,875,202,261 distinct odd sites at or above twice the minimum**. This combines the [suffix-halving bound](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md) with the [exit-height debit](https://github.com/eliottcassidy2000/math/blob/8aef0f52760e50753dd877286b36556b0eb66db4/research/weil-collatz-exit-weighted-reciprocal-gap-budget.md). It is a necessary shape constraint, not a new period exclusion.

Use C(0)=0 and C(q+1)=3C(q)+2^bitlength(3^q) for the minimum charge per chain of q gaps in the suffix relaxation. In a sector q=floor(n/p), let L=C(q+1)-C(q) and interpolated width F=nL-p(qL-C(q)). The recurrence gives C(q)<L/2 and increasing first differences. Accordingly F<=nL and the same monotonicity proof applies: at fixed s the ratio F/(k-s/2-e/5) decreases as e increases up to e=s, and then decreases as s grows in the tested regime 3s+1<=n/2. One can charge suffix halvings and keep the height debit from each real exit simultaneously. The replay uses the parent logarithm enclosure. The cutoff guard is valid because C(q)>=3^q-1 by induction.

Set csv to the linked CSV contents:

```js
const S=10n**65n;
function logInterval(d) {
  let lo=0n;
  for(let j=0n;j<70n;j++) lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
  const den=141n*d**139n*(d*d-1n);
  return [lo,lo+70n+(2n*S+den-1n)/den];
}
const [lo2]=logInterval(3n),[,hi3]=logInterval(2n);
const C=[0n,2n];for(let j=1;j<=200;j++) C.push(3n*C[j]+(1n<<BigInt((3n**BigInt(j)).toString(2).length)));
let rows=0,best=null;
for(const line of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=line.split(",").map(BigInt), D=h*lo2-k*hi3;
  if(D<=0n || 3n**199n*3n*D<k*S) throw Error("cutoff");
  const ok=s=>{
    const n=k-s-1n,p=3n*s+1n,q=n/p,r=n%p;
    if(q>200n)return false;
    const F=(p-r)*C[Number(q)]+r*C[Number(q)+1];
    return 30n*D*F < (10n*k-7n*s)*S;
  };
  let l=0n,u=(k-3n)/7n;
  if(!ok(u))throw Error("search range");
  while(l<u){const s=(l+u)>>1n;if(ok(s))u=s;else l=s+1n;}
  if(!best || l<best[1]) best=[N,l];
  rows++; 
}
if(rows!==447 || best[0]!==11115567857750527n || best[1]!==44680875202261n)
  throw Error("unexpected result");
```
