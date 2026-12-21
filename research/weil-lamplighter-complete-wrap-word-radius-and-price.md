# The complete affine wrap has an exact word metric and exponential price

For the [rung 0 versus ω lamplighter clock](https://github.com/eliottcassidy2000/math/blob/06adc9378cb1390ac11b6645787a08890a8d0670/research/weil-halting-complete-affine-wrap-lamplighter-omega.md), let the halting marked wrap be AGL₁(F_q) with generators translation by 1 and dilation by a primitive u. Distinguish this variable primitive dilation from the fixed-base [two-rail integer envelope](https://github.com/eliottcassidy2000/math/blob/0ca727dd00c8e56232ab866579401fe33798f311/research/hadamard-affine-word-radius-exact-integer-envelope.md).

**Exact word radius.** The shortest distinguishing word has length
```
min(q−1, min_{P≠0, P(u)=0} {2 deg P + ||P||₁}),
```
where P is an integer polynomial with nonzero constant and leading coefficient; evaluation is in F_q. In degree zero nonzero multiples of q count, but are longer than q−1. Indeed the wrap is a quotient. If the word's shift exponent is nonzero, it must be a multiple of q−1. Otherwise the closed height walk must visit both ends of the exponent support, costing at least twice its diameter in shift letters, and gathering translations costs the coefficient ℓ¹ norm. Translating the support to start at exponent zero does not change the root test. Ascending once, delivering the prescribed powers at each height and descending directly constructs a word at equality. This uses the [two-rail staircase mechanism](https://github.com/eliottcassidy2000/math/blob/411201504547fbe151be89680f0c30b4c4f7b45d/research/nemenyi-affine-halting-first-visible-word-radius.md), with a different root condition.

**Cost of hiding through h letters.** If Q(h) is the least prime q with some primitive u hiding all such words, and λ≈1.83929 satisfies λ³=λ²+λ+1, then
```
 c·(1+sqrt(2))^(h/2)/h  <= Q(h) <= C·h²·λ^h
```
for universal positive constants and h≥2. This is a linear bit budget, not a sharp exponential rate.

*Lower bound.* Set H=floor(h/2)+1. Take integer coefficient tuples of a common length m with m+||a||₁=H. A difference of two such tuples gives a polynomial of cost at most 2(m−1)+2(H−m)≤h. Hence evaluation on them must be injective. Over all m, the coefficient of z^H in 1/(1−z(1+z)/(1−z))=(1−z)/(1−2z−z²) counts these tuples. It grows as a positive constant times (1+sqrt(2))^H, so one of at most H lengths supplies at least that count divided by H. Unlike the integer-envelope test, this is a pigeonhole bound on evaluations, with no reference to P's magnitude.

*Upper bound.* A coefficient contributes 2+|a| in the word metric plus 2 convention: a tuple of length m has 2m+||a||₁=2 deg P+||P||₁+2 for normalized P. The generating function 1/(1−z²(1+z)/(1−z))=(1−z)/(1−z−z²−z³) bounds the number of tuples by O(λ^h); this follows also by the positive tribonacci recurrence. Their degrees sum to O(hλ^h). Choose q above the possible coefficient magnitudes and q−1 above h. For n with k distinct prime divisors, sorting them gives φ(n)/n≥∏_{i=1}^k i/(i+1)=1/(k+1)≥1/(1+log₂n). Bertrand's postulate thus supplies q=O(h²λ^h) for which the primitive roots outnumber the sum of degrees. One primitive root avoids every bad polynomial. No claim about a fixed u being a primitive root infinitely often is used.

## Exact small-radius replay

For h=4,…,15 the least primes are:

    7, 11, 17, 29, 47, 67, 107, 163, 251, 479, 641, 1307

At h=15 exactly u=294 and u=858 work in the first prime field. The replay keeps all nonzero endpoint coefficients, tests polynomial residue and full dilation order independently, and includes every smaller prime with q−1>h. This explicitly prices agreement on the finite panels in [Euclid's marked-closure criterion](https://github.com/eliottcassidy2000/math/blob/52d6cfdedeba10a08dfefdcb3048f251c0aa917b/research/euclid-halting-marked-closure-and-finite-presentation-barrier.md); it does not change which branch is infinite.

```js
const census=function(lo,hi){
const gcd=(a,b)=>b?gcd(b,a%b):a, factors=n=>{const a=[];for(let q=2;q*q<=n;q++)if(n%q===0){a.push(q);while(n%q===0)n/=q;}if(n>1)a.push(n);return a;};
const modpow=(x,n,p)=>{let r=1;while(n){if(n&1)r=r*x%p;x=x*x%p;n>>=1;}return r;};
const ps=[];for(let i=3;i<20000;i+=2)if(!ps.some(p=>p*p<=i&&i%p===0))ps.push(i);
const out=[];
for(let h=lo;h<=hi;h++){
 const pol=[];for(let d=1;2*d+2<=h;d++){const v=[];function go(i,r){if(i>d){pol.push(v.slice());return;}for(let x=-r;x<=r;x++)if(x||i&&i<d){v[i]=x;go(i+1,r-Math.abs(x));}}go(0,h-2*d);}
 let ans=null;outer:for(const p of ps){if(p<=h+1)continue;const F=factors(p-1),good=[];for(let u=2;u<p;u++)if(F.every(l=>modpow(u,(p-1)/l,p)!==1)&&pol.every(v=>v.reduceRight((s,c)=>(s*u+c)%p,0)!==0))good.push(u);
 if(good.length){ans=[p,good];break outer;}}
 out.push([h,pol.length,ans]);
}
return out;
};
const r=census(4,15);
if(String(r.map(x=>x[2][0]))!=="7,11,17,29,47,67,107,163,251,479,641,1307"||
   String(r.at(-1)[2][1])!=="294,858")throw Error("bad census");
```
