# Cap-seven adjacency: the eventual wheel ranking already holds at every cutoff ≥110

[Hadamard's pure-death law](https://github.com/eliottcassidy2000/math/blob/bf78cb2d73520593e74272e7dea043c6a86491e5/research/hadamard-gilbreath-adjacency-wheel-pure-death-tail.md) orders six reversal pairs by their eventual CRT guard failure. The exact same strict order holds at **every wheel cutoff at least 110**, not just asymptotically. In order of increasing failure it is:

    724272427242  651545154515  724272427246
    765154515451  376515451545  765154515673

This is about conditional uniform CRT phases that keep the marked sites admissible. It is not an ordering of prime frequencies. In particular the word at the actual record is last.

## Proof

Let U be the number of unguarded omitted sites at cutoff 110. The exact counts below show that for every adjacent pair X,Y in the displayed order, and every positive integer t,
`E[min(U_X,t)] < E[min(U_Y,t)]`.
This is an increasing concave comparison, not first-order stochastic dominance. The second and third shapes actually cross: the third has a bigger probability of at least one hole, but the second can leave nine holes and the third cannot.

Beyond 110 all relevant offsets are distinct modulo each new prime. Label up to 17 prospective remaining sites, using dummy labels where necessary. Independently at each new wheel prime p, each label is chosen with probability 1/(p−13), and some other outcome accounts for the remaining probability. This common model is possible since p−13 exceeds 17, and the marginal law on the j actual labels agrees with the wheel. Let f(j) be the probability that at least one of the first j labels is unhit at the end of the new wheels. The increment d_j=f(j+1)−f(j) is, by exchangeability, the probability that a fixed extra label remains unhit while all first j labels are hit. These events shrink as j grows, so d_j≥d_(j+1)≥0. Moreover d_0−d_1 equals the chance that two named labels remain unhit. It is positive for every finite cutoff. Now write the difference in failure as `sum_j d_j [Pr(U_Y>j) − Pr(U_X>j)]`. The prefix sums of the square brackets are exactly the differences in the clipped expectations above. Summation by parts proves nonnegativity, and the term (d_0−d_1) times the strictly positive first prefix proves strictness. Reflection preserves the phase counts. The same calculation orders the expectation of any increasing concave payoff applied directly to U at cutoff 110; ordinary stochastic ordering would be too strong.

## Exact replay

At each prime group all admissible residues by their hole-hit mask and retain their integer multiplicities. OR gives composition of masks. All comparisons use cross-multiplied integers.

```js
const words=["724272427242","651545154515","724272427246","765154515451","376515451545","765154515673"];
const P=[];for(let p=2;p<=110;p++)if(P.every(d=>d*d>p||p%d))P.push(p);
const law=w=>{
 const A=[0];for(const d of w)A.push(A.at(-1)+2*Number(d));
 const rows=P.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p))]);
 const H=Array.from({length:A.at(-1)-1},(_,i)=>i+1)
  .filter(h=>!A.includes(h)&&rows.every(([p,V])=>V.length!==1||(h+V[0])%p));
 let D=new Map([[0,1n]]);
 for(const[p,V]of rows){
  if(!V.length)throw Error("inadmissible");
  if(V.length===1)continue;
  const masks=new Map;
  for(const r of V){const m=H.reduce((s,h,i)=>s|((h+r)%p===0?1<<i:0),0);masks.set(m,(masks.get(m)??0n)+1n);}
  const J=new Map;
  for(const [s,a]of D)for(const [m,b]of masks){const t=s|m;J.set(t,(J.get(t)??0n)+a*b);}
  D=J;
 }
 const a=Array(H.length+1).fill(0n);let T=0n;
 for(const[m,c]of D){const j=H.length-m.toString(2).replaceAll("0","").length;a[j]+=c;T+=c;}
 return {a,T};
};
const laws=words.map(law);
for(let i=1;i<words.length;i++){
 const l=laws[i-1],r=laws[i];let s=0n,cross=false;
 for(let j=0;j<=17;j++){
  const tail=a=>a.slice(j+1).reduce((t,x)=>t+x,0n);
  const d=tail(r.a)*l.T-tail(l.a)*r.T;
  s+=d;if(s<=0n)throw Error("clipped order");
  if(d<0n)cross=true;
 }
 if(cross!==(i===2))throw Error("ordinary stochastic comparison");
}
console.log("six reversal-pairs strictly ordered at every later wheel");
```

## Archive lenses

- [July maximum-gap stochastic dominance failure](https://github.com/eliottcassidy2000/math/commit/a3d2d7b1ce869a35bc94c10cb39d46b9e28f2afc): test every tail before treating an average ranking as a distribution ranking.
- [June seven-sector moment dual](https://github.com/eliottcassidy2000/math/commit/c53fa7b55ff09d8b193ff9a8b566ffc35f410f75): use a family of small test functions, here clipped counts instead of a moment polynomial.
- [June absolute-convergence boundary and Abel summation](https://github.com/eliottcassidy2000/math/commit/8d9999211ad109d19f2c0bcb2575021652c84f7b): replace raw sign checks by prefix-sum checks; the wheel uses an exact finite version and no convergence claim.

## Joint admission and coverage: the actual record's shape takes first place at 37,547

[Euler counted](https://github.com/eliottcassidy2000/math/blob/5e30e61cc8f50601729076806ce789a80a762e7e/research/euler-gilbreath-cap-seven-density-vs-guard.md) marked-compatible phases before conditioning. Multiplying by conditional guard success, or directly keeping **unnormalized** counts, gives a different ranking. Index the six displayed words by 0 through 5. From 110 through the first takeover the exact descending order changes at these primes:
    
    110       0 2 1 5 4 3
    241       0 2 5 1 4 3
    1,381     0 5 2 1 4 3
    37,547    5 0 2 1 4 3

Shape 5 stays first at every later cutoff. This is a joint uniform CRT density, not a prime count. Common prime factors in the full wheel denominator cancel.

To certify permanence, at 37,547 let D_j be the difference between the unnormalized phase counts with j holes, comparing shape 5 against one competitor. The exact check below gives strictly positive total and positive double prefixes `sum_(j≤t) (t+1−j) D_j` for every t≤17. Any future complete-coverage probability g(j) is convex and decreasing in j by the label argument above. On the finite support a nonnegative decreasing convex sequence is a nonnegative combination of the constant function and the functions `max(t+1−j,0)`: subtract its last value and express its decreasing downward increments by their successive drops. The joint density difference is thus positive for every future wheel.

Append this to the replay above:

```js
let A=laws.map(x=>x.a.slice()), prev="", C=[];
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
for(let p=110;p<=37547;p++){
 if(p!==110&&!prime(p))continue;
 if(p!==110){const q=BigInt(p-13);
  A=A.map(a=>a.map((v,j)=>v*(q-BigInt(j))+(a[j+1]??0n)*BigInt(j+1)));
 }
 const r=A.map((a,i)=>[a[0],i]).sort((x,y)=>x[0]>y[0]?-1:x[0]<y[0]?1:0).map(x=>x[1]).join("");
 if(r!==prev){C.push([p,r]);prev=r;}
}
if(JSON.stringify(C)!==JSON.stringify([[110,"021543"],[241,"025143"],[1381,"052143"],[37547,"502143"]]))throw Error("crossings");
for(let k=0;k<5;k++){
 let c=0n,s=0n;
 for(let j=0;j<=17;j++){
  c+=(A[5][j]??0n)-(A[k][j]??0n);
  s+=c;if(s<=0n)throw Error("double prefix");
 }
 if(c<=0n)throw Error("total");
}
console.log(C);
```
