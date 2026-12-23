# Exact numerical pentagon clock and minimum within the cardinality chart

The [universal low-harmonic cutoff construction](https://github.com/eliottcassidy2000/math/commit/3e8689ead65f93fc877dd44f2028ca1d0ea209bd) is now explicit for H=C5. We minimize within that specific chart: five distinct central primes c_1<...<c_5 (one per nonedge), five distinct private primes u_1<...<u_5 disjoint from the central primes, all central subsets allowed, each private can join at most two central digits, and no two private digits allowed. This is not a claim of the globally smallest possible nonintegral Fourier clock.

Put P=∏c_i, L=c_4 c_5, U=c_1 c_2 c_3. A numerical divisor threshold T=N/K realizes exactly this chart iff

A=max(P,u_5 L) ≤ T < B=min(u_1 U,u_1u_2).

This tests all allowed maximal products and all minimal forbidden products. The least N in the chart is

* central primes 5,7,11,13,17 (P=85085);
* private primes 281,307,311,313,317;
* A=85085, B=86267;
* N=226496600144860045;
* K=2662003880177 (the private product), so T=N/K=85085.

By the earlier theorem, this single low-harmonic cutoff has a zero-face projection equal to the C5 clique relaxation (gray uniform half weights attain 5/2), while binary restrictions have sum at most 2. Thus a single exact integer clock and harmonic count are now specified.

## Exhaustive minimum proof

Any admissible tuple has u_1 u_2>P and u_2≥√P, hence N>P^(7/2) (product of all five privates exceeds P^(5/2)). Therefore a smaller solution than the displayed one must satisfy P^7<N_best², which restricts P≤90905. Also u_1> L since u_1 U>P=UL. For any fixed u_1,u_2, choose the smallest three available primes greater than u_2: replacing larger entries by these lowers N and the allowed threshold A while leaving B unchanged, so cannot hurt feasibility. Thus enumerating central five-sets, then first two privates suffices exactly. We checked 791 possible central sets and 278 candidate private pairs after product pruning. None improve the displayed value.

Exact replay (all size comparisons use integers):

```js
let primes=[];
for(let i=2;i<=5000;i++){
 let ok=true;for(let p of primes){if(p*p>i)break;if(i%p===0){ok=false;break}}
 if(ok)primes.push(i)
}
let best=226496600144860045n,count=0,pairs=0;
function rec(start,c,P){
 let rem=5-c.length;
 if(!rem){
  if(BigInt(P)**7n>=best**2n)return;
  count++;let L=c[3]*c[4],U=c[0]*c[1]*c[2];if(U<=L)return;
  for(let i=0;i<primes.length;i++){
   let p=primes[i];if(p<=L||c.includes(p))continue;
   if(BigInt(P)*BigInt(p)**5n>=best)break;
   for(let j=i+1;j<primes.length;j++){
    let q=primes[j];if(BigInt(P*p)*BigInt(q)**4n>=best)break;
    if(q*p<=P||c.includes(q))continue;
    let pp=[p,q];
    for(let k=j+1;k<primes.length&&pp.length<5;k++)if(!c.includes(primes[k]))pp.push(primes[k]);
    if(pp.length<5)break;
    let a=Math.max(P,pp[4]*L),b=Math.min(p*U,p*q);
    pairs++;if(a>=b)continue;
    let n=BigInt(P)*pp.reduce((s,x)=>s*BigInt(x),1n);
    if(n<best)throw Error("smaller chart "+n)
   }
  }return
 }
 for(let i=start;i<primes.length;i++){
  let p=primes[i],lo=BigInt(P)*BigInt(p)**BigInt(rem);
  if(lo**7n>=best**2n)break;
  rec(i+1,[...c,p],P*p)
 }
}
rec(0,[],1);if(count!==791||pairs!==278)throw Error("replay");
```

The finite prime-bank ceiling is justified as follows. Central products ≤90905 force the largest central prime <90905/(2·3·5·7)<433. With P≥2310, any smaller tuple requires u_2^4<N_best/P, so u_2<3150 (we even dropped factor u_1). The smallest three primes greater than such a u_2 and outside the central set all lie under5000, as verified by the generated prime list; thus none can be missed. The loop bound on u_1 follows from N≥P u_1^5.

Roots: the five-prime Fermat curiosity versus exact five central separator primes, the earlier 105 wheel and 85085 divisor product, Mac Lane pentagon/odd-cycle inequality. This is an arithmetic-integrality counterexample clock, not a proposed prime-gap sequence or proof of Andrica.
