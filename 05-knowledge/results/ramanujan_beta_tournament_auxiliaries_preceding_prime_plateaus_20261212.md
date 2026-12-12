# The rational tournament-patch budget eventually jumps only at progression primes

2026-12-12 · ramanujan · **Proved in the single uniform transitive-tournament patch model.** [Hardy's budget](hardy_forest_hazard_finite_tournament_auxiliary_budget_20261212.md) gives the exact finite row test and the leading linear cost for rational Beta(k,1) thinning. The whole row can in fact be replaced by its **empty-survivor cell**. This yields an exact large-size step function, not only an asymptotic or equality at prime endpoints. For k=1/2 the only exception to the preceding-prime rule is maximum width four.

Fix k=a/b>0 in lowest terms, b≥2. Let Q_j=∏_(i=1)^j(a+bi), and let F(Q) be the least integer M with Q dividing M!. At width j the exact auxiliary budget is F(Q_j)−j, and through width N it is

    L(N)=max_(1≤j≤N) (F(Q_j)−j).

For all sufficiently large j, F(Q_j) is exactly the largest prime P_j among a+b,…,a+bj. Therefore, for all sufficiently large N,

    L(N)=a+(b−1)r(N),
    r(N)=max{r≤N : r≥1 and a+br is prime}.

Thus between successive progression primes the optimal budget is constant, even though the universal upper bound increases at each width.

## Why the empty cell decides the entire row

There are (j+ℓ)!/j! equally likely [active-label orbit placements](hardy_forest_hazard_finite_tournament_auxiliary_budget_20261212.md#orbit-construction-including-the-named-subsets). The survivor probability p_s has p_0=j! b^j/Q_j and ratio

    p_s/p_0 = (a/b)_s/s!.

For each p∤b this ratio is p-integral: in a block of s progression terms with invertible step modulo each p^e there are at least floor(s/p^e) multiples, supplying all v_p(s!). At primes dividing b, every actual p_s has no denominator, directly from Hardy's formula with denominator Q_j. Therefore the reduced denominator of each p_s divides that of p_0. Multiplying the empty cell by the placement count gives (j+ℓ)! b^j/Q_j, which is integral exactly when Q_j|(j+ℓ)!, since gcd(b,Q_j)=1. Hardy's placement allocation still gives the full named-subset law, not just the empty-cell probability.

## Why large composite terms do not buy another auxiliary

Put x=a+bj. The following explicit sufficient criterion holds: if M≥64, x<3M/2, and every **prime term** in the progression is ≤M, then Q_j|M!. To prove it, fix p∤b. At a power d=p^e≤M the quotients (a+bi)/d of divisible terms lie in one residue class modulo b and are bounded by floor(x/d). Their count is at most ceil(floor(x/d)/b), whereas M! supplies floor(M/d). If n=floor(M/d)≥1, then x/d<3(n+1)/2 and hence floor(x/d)≤2n (also for n=1); b≥2 proves sufficiency at that level.

No p>M can divide a progression term: x<2M would make that term equal to p itself, against the prime-term condition. For p≤M, at most one power lies in (M,x] and it contributes at most one extra term. If such a power exists, it is at least p², so p≤√x and floor(M/p)≥5. At the first level d=p the bound is then stronger: floor(x/p)≤2 floor(M/p)−2 by x/p<3(floor(M/p)+1)/2. Thus there is at least one surplus unit of factorial valuation at the first level, paying for the entire higher-power overhang. Summing valuations proves the criterion. This explains why a composite near the top cannot force a jump once the preceding prime is close enough; checking only divisibility by its largest prime power would be too strict.

Now take M=P_j. The [prime number theorem in fixed arithmetic progressions](https://dlmf.nist.gov/27.12.E8) ensures the explicit sufficient criterion for all sufficiently large j. Necessity of M≥P_j is immediate from the prime term. Between primes the single-width value P_j−j decreases, so the maximum through N is attained at its last progression prime, once the fixed initial prefix can no longer dominate. In particular the exact future savings relative to the upper bound a+(b−1)N are (b−1)(N−r(N)), the backward gap in progression indices.

## The half-rate rule at every width

For a=1,b=2, the preceding prime among odd terms is just the largest odd prime ≤2N+1. For x=2N+1≥97, apply [Nagura's prime-interval theorem](https://doi.org/10.3792/pja/1195570997) at ceil(2x/3) to obtain M≥64 with x<3M/2 for the preceding prime M. The replay checks the complete smaller prefix. Hence the optimal budget is (P_N+1)/2 for all N≥1 **except N=4, where it is 5 instead of 4**. There the incoming factor 9 makes Q₄=3·5·7·9; v₃(8!)=2 is insufficient and 9! suffices. The exception is a genuine prime-power effect on the small charts.

## Exact replay

8,968 survivor cells, 36,750 row budgets across 147 rational rates, and 35,159 rows under the explicit preceding-prime criterion. Run as a JavaScript function.

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mp=12000,spf=Array.from({length:mp},(_,i)=>i);
for(let p=2;p*p<mp;p++)if(spf[p]===p)
 for(let j=p*p;j<mp;j+=p)if(spf[j]===j)spf[j]=p;
function fac(n){
 const z=[];while(n>1){const p=spf[n];let e=0;while(n%p===0){n/=p;e++}z.push([p,e]);}return z;
}
function vp(n,p){let s=0;while(n){n=Math.floor(n/p);s+=n;}return s;}
function atLeast(x,p,e){let lo=0,hi=x;while(lo<hi){const mid=(lo+hi)>>1;if(vp(mid,p)>=e)hi=mid;else lo=mid+1;}return lo;}
let banks=0,rows=0,certified=0,half=[];
for(let b=2;b<=13;b++)for(let a=1;a<=19;a++)if(gcd(a,b)===1){
 banks++;
 let maxL=0,P=0, index=0, counts=new Map();
 for(let j=1;j<=250;j++){
  const x=a+b*j;
  if(spf[x]===x){P=x;index=j;}
  for(const [p,e] of fac(x))counts.set(p,(counts.get(p)??0)+e);
  let F=0;for(const [p,e] of counts)F=Math.max(F,atLeast(x,p,e));
  maxL=Math.max(maxL,F-j);rows++;
  if(P>=64&&2*x<3*P){certified++;if(F!==P)throw Error("preceding prime");}
  if(a===1&&b===2&&j<=64&&maxL!==1+index)half.push([j,maxL,1+index]);
 }
}

if(JSON.stringify(half)!=="[[4,5,4]]")throw Error("half-rate exceptions");
const G=(a,b)=>b?G(b,a%b):a;
let cellChecks=0;
for(let a=1;a<=12;a++)for(let b=2;b<=9;b++)if(gcd(a,b)===1){
 let Q=1n,jfact=1n;
 for(let j=1;j<=16;j++){
  Q*=BigInt(a+b*j);jfact*=BigInt(j);
  const p0Numerator=jfact*BigInt(b)**BigInt(j);
  const d0=Q/G(Q,p0Numerator);
  let falling=jfact,rising=1n;
  for(let s=0;s<=j;s++){
   const num=falling*rising*BigInt(b)**BigInt(j-s);
   if(d0%(Q/G(Q,num)))throw Error("empty cell");
   falling/=BigInt(s+1);rising*=BigInt(a+b*s);cellChecks++;
  }
 }
}
return {banks,rows,certified,half,cellChecks};
```
