# Full modular zero-board distance is governed by the first two primes

The [finite puncture core](https://github.com/eliottcassidy2000/math/blob/d46b705399c4961e91738ee2731f0d05db92b5fa/research/folded-zero-wedge-fault-puncture-sharp-finite-row-core.md) allows some rows to be dropped. Here keep every row indexed by a proper divisor a>1 of n, and use every folded physical column x=1,…,floor(n/2), with entry [n divides ax]. Write p<q for the first two distinct prime factors when present. The exact minimum row distance is the lesser of the following candidates, ignoring any absent candidate:
```
floor(p/2)+floor(q/2)                 if q exists,
p(p−1)/2                             if p² is a proper divisor of n.
```
If neither candidate exists, there are fewer than two rows and no distance constraint. Thus for full-row survival no finite graph search is required. Selecting a least column bank, or retaining only a maximum subset once this distance fails, are different problems.

## Proof

Writing F(a)=floor(a/2), the pair distance is F(a)+F(b)−2F(gcd(a,b)). For incomparable rows, set a=gx,b=gy with x,y>1 coprime. Each summand F(gx)−F(g) is at least F(x): for g=1 equality holds, and for g≥2 one has gx≥g+x. The two reduced labels contain distinct prime factors. Their sum of F values is at least F(p)+F(q), attained by rows p,q whenever both exist.

For comparable a|b we have a≤b/p. Their distance is at least F(b)−floor(b/(2p)); this is nondecreasing in b because every denominator jump at a multiple of 2p is also a numerator jump. If p² is proper, b≥p² and the indicated bound is attained at p,p². Otherwise, in the mixed-prime case b≥pq: a proper composite either uses two factors, or is a power of a prime at least q. At b=pq the bound is F(pq)−F(q), at least F(p)+F(q). For p=2 this is equality, and for p≥3 it follows by p,q odd and direct substitution. For a prime power with no proper p² there is at most one row. This proves the formula over all moduli.

## Density of fault-surviving moduli

Let ρ_d be the natural density of moduli whose full folded table can distinguish all proper rows at distance d. For fixed integer d≥2, put
```
Q(z) = ∏_(prime ℓ≤z)(1−1/ℓ)
L_p = max(p, 2(d−floor(p/2))−1).
```
Exactly
```
ρ_d = Q(2d) + Σ_(prime p≤2d) Q(L_p) / c_p,
c_p = p if p(p−1)/2<d, and p−1 otherwise.
```
Partition by the smallest prime p. If p≤2d, every other prime up to L_p is excluded by the first candidate. When p(p−1)/2<d the exponent of p must be exactly one, apart from the single modulus p² that does not affect density. CRT gives the product factors: relative to excluding p, permitting exactly one factor p multiplies the density by 1/p, and permitting any positive valuation by 1/(p−1). If the least prime exceeds 2d there is no obstruction. The smallest densities are ρ₂=3/4, ρ₃=2/3, ρ₄=5/9.

The large-d law is
```
ρ_d ~ e^(−γ) log log d / log d.
```
For the upper bound, at most one distinct prime ≤d can divide n, so ρ_d≤Q(d)(1+Σ_(p≤d)1/(p−1)). For the lower bound allow either no primes ≤2d or exactly one prime p≤d at exponent one and no other prime ≤2d. This gives ρ_d≥Q(2d)(1+Σ_(p≤d)1/p). The two bounds agree asymptotically by the [Mertens product and reciprocal-prime estimates](https://math.colgate.edu/~integers/graham17/graham17.pdf). The factor log log d is real: restricting to rough moduli would miss the one-small-prime slice. The order of limits is fixed d first and modulus cutoff to infinity, then d to infinity.

For t wrong cells and s erased cells in one folded row, set d=2t+s+1. This is the same kind of distance test as the [heptagon page bank](https://github.com/eliottcassidy2000/math/blob/29bd38ebfe02e446eb2559a29786de35f4be4d54/research/littlewood-heptagon-switching-page-fault-exact-budgets.md), but its private distinguishing coordinates arise from divisibility, not diagonals. It is not a prime-run estimate.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a, F=x=>Math.floor(x/2);
function formula(n){
 let x=n, P=[];for(let p=2;p*p<=x;p++)if(x%p===0){P.push(p);while(x%p===0)x/=p;}if(x>1)P.push(x);
 const [p,q]=P;
 let k=q?F(p)+F(q):Infinity;
 if(p&&n>p*p&&n%(p*p)===0)k=Math.min(k,p*(p-1)/2);
 return k;
}
for(let n=2;n<=10000;n++){
 let D=[];for(let a=2;a*a<=n;a++)if(n%a===0){D.push(a);if(n/a!==a)D.push(n/a);}
 let want=Infinity;for(let i=0;i<D.length;i++)for(let j=0;j<i;j++)want=Math.min(want,F(D[i])+F(D[j])-2*F(gcd(D[i],D[j])));
 if(formula(n)!==want)throw Error(n+" "+want+" "+formula(n));
}
const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41];
const Q=z=>ps.filter(p=>p<=z).reduce((v,p)=>v*(1-1/p),1);
const density=d=>Q(2*d)+ps.filter(p=>p<=2*d).reduce((s,p)=>s+Q(Math.max(p,2*(d-F(p))-1))/(p*(p-1)/2<d?p:p-1),0);
if(Math.abs(density(2)-3/4)>1e-10||Math.abs(density(3)-2/3)>1e-10)throw Error("density");

```
