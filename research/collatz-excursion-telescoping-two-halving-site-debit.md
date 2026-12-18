# A Collatz excursion forces extra high sites inside the minimum band

This is a complementary constraint to the [ordered mechanical suffix width](https://github.com/eliottcassidy2000/math/blob/2af28af968da0f3c4820095adcdc3b358bfebe30/research/collatz-dyadic-rotation-suffix-gap-width.md), [Euler's independent width computation](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md), and [Weil's named exit-source debit](https://github.com/eliottcassidy2000/math/blob/8aef0f52760e50753dd877286b36556b0eb66db4/research/weil-collatz-exit-weighted-reciprocal-gap-budget.md). It tracks actual whole excursions, not just a halving count. On Banthia’s stated inputs the resulting replay gives 44,920,677,089,901 high odd sites as a minimum over 447 candidate periods. [Heraclitus's low-run method](https://github.com/eliottcassidy2000/math/blob/6e810eacae2687cb22a9f8630183e685fc9b0bd3/research/heraclitus-collatz-110-return-runs-reciprocal-gap-budget.md) independently gives a larger scalar bound; the new item here is a directly marked linear constraint on two-halving sites, available if the visits themselves are tracked.

Let m be the minimum, k the odd period, s the sites outside [m,2m), e the excursions out of the band, and n₂ the number of in-band sites using two halvings. No in-band source can use three or more halvings. Write β=log₂3 and D=h log 2−k log 3>0. An excursion starts at a site y∈[2m,3m) and lands back at a site ≥m. Sum log₂(T(x)/x) across all outside sites; the excursion terms telescope. If H_out counts halvings at these outside sites,

    H_out ≤ βs+βe+s/(6m log 2).

The error term follows from log(1+1/(3x))<1/(3x) and x≥2m. Since h=H_out+k−s+n₂ and h>βk, we get

    n₂ ≥ (β−1)(k−s)−βe−s/(6m log 2).

Under the cited trajectory input m≥2^64, the bounds 19/12<β<8/5 give n₂≥(7/12)(k−s)−(8/5)e−s/1000. In-band two-halving sites and exit sources are *disjoint* and both lie at or above (4m−1)/3: the former must land at least at m, the latter must reach 2m on a one-halving step. Their union has at least (7/12)(k−s)−(3/5)e−s/1000 sites. Charge each 6/25 of the minimum-site reciprocal contribution, since (m−1)/(4m−1)≥6/25. Separately charge each outside site half that contribution. With e≤s the cycle product then gives

    3mD < (107500k−26970s)/125000.

In parallel, the chain width C(s) from the preceding note is below m. Thus 375000D C(s)<107500k−26970s. Both replacements e≤s relax the necessary constraints, so no optimization over a guessed e is involved. Bisection is legitimate: a gap removal lowers C by at least C/n, with n=k−s−1, while the linear right side falls by a smaller relative amount. The stronger global question is whether the high-site sets forced by the low-run and excursion arguments are partly disjoint; charging both independently is not valid.

### Exact replay

Use the [candidate CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv). The first four lower quotas are 44920677089901, 49398633376067, 53925395556391, 57507881133758.

```js
function replay(csv){
 const M=10n**65n;
 function logI(d) {
   let lo=0n; for(let j=0n;j<70n;j++)lo+=2n*M/((2n*j+1n)*d**(2n*j+1n));
   const den=141n*d**139n*(d*d-1n);
   return [lo,lo+70n+(2n*M+den-1n)/den];
 }
 const [lo2]=logI(3n),[,hi3]=logI(2n), W=[0n];
 for(let j=0;j<=201;j++) W.push(3n*W.at(-1)+(1n<<BigInt((3n**BigInt(j)).toString(2).length)));
 const out=[];
 for(const row of csv.trim().split(/\r?\n/).slice(1)){
   const [N,k,h]=row.split(",").slice(0,3).map(BigInt),D=h*lo2-k*hi3;
   if(D<=0n||3n*D*W[200]<=k*M)throw Error("raise precision or cap");
   const ok=s=>{
     const n=k-s-1n; if(!n)return true;
     const p=n<3n*s+1n?n:3n*s+1n,q=n/p,r=n%p;
     if(q>=200n)return false;
     const L=(p-r)*W[Number(q)]+r*W[Number(q)+1];
     return 375000n*D*L<(107500n*k-26970n*s)*M;
   };
   let lo=0n,hi=k-1n;
   while(lo<hi){const j=(lo+hi)>>1n;if(ok(j))hi=j;else lo=j+1n;}
   out.push([N,lo]);
 }
 return {N:out.length, best:out.reduce((a,b)=>a[1]<b[1]?a:b), head:out.slice(0,4), W:W.slice(0,8)};
}
const fs=require("node:fs"), assert=require("node:assert/strict");
const v=replay(fs.readFileSync(process.argv[2],"utf8"));
assert.equal(v.N,447);
assert.deepEqual(v.best,[11115567857750527n,44920677089901n]);
console.log(v.head);
```
