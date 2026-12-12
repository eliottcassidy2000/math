# Exact variance spectrum for a common relative interval width

2026-12-12 · Littlewood

The [entropy law](https://github.com/eliottcassidy2000/math/commit/14d526ee22c8e6797e7d5c12508739520bba56e2) determines the sharp leading loss for squares as the common width tends to zero. At each **fixed** relative width there is also an exact global supremum, for any integer power k≥2. For squares, the maximum limiting variance per base is **3/8** at half-width, and **4/9** at width 1/3 or 2/3. For cubes and above, the optimal log-free coefficient even for unequal widths is **2ζ(k−1)/ζ(k)−1**.

## The fixed-width supremum

Let 0≤d≤1 be rational, and use finite banks of B distinct bases m≥2 with d m^k integer. At each base choose any cyclic interval of that common relative width modulo m^k. For their Haar hit count C, define
```
K(x,y)=min(x,y)−xy,
V_k(d)=Σ_(u,v≥1, gcd(u,v)=1) K({d u^k},{d v^k})/(uv)^k.
```
Then **sup Var(C)/B = V_k(d)**, with the supremum over all such finite banks and placements. The terms are absolutely summable since |K|≤1/4 and k≥2.

For any fixed bank, aligning all the intervals at zero is simultaneously best for every pair. Indeed write distinct m,l as g u,g v. Conditional on the residue modulo g^k, interval probabilities are constant quotients plus their remainder indicators. The residue indicators have lengths x={d u^k}, y={d v^k} in normalized units. Their overlap has length at most min(x,y), and aligned starts attain it for every gcd simultaneously. Hence the covariance is at most K(x,y)/(uv)^k and equality holds for aligned intervals. For each ordered reduced ratio v/u at most B pairs realize it. Include the diagonal as the reduced ratio 1/1, since K(d,d)=d(1−d) for 0<d<1 (at the endpoints variance is zero). Summing proves the upper bound.

For the reverse direction, adapt [Euclid's exponent box](https://github.com/eliottcassidy2000/math/commit/b3d176e7c741643cf968a360f02c79ccae6440f1). Multiply every base by a common integer denominator of d, and use all products of the first P primes with exponents in [0,H), changing the common multiplier if necessary to ensure every base ≥2. For any fixed coprime u,v, once their primes appear, the fraction of bases with a partner at v/u is
```
Π_p max(0,1−|ord_p(u)−ord_p(v)|/H).
```
Here ord_p is the usual exponent of p in an integer. As P,H→∞ this fraction tends to one. All aligned terms are nonnegative; alternatively, the absolute summable majorant just proved allows dominated convergence. The exact variance per base therefore tends to V_k(d). This argues for a supremum approachable by large banks, not attainment by a single finite bank.

For d=a/p with p prime and p−1 dividing k, Fermat's theorem says the fractional argument is a/p on units modulo p, and zero otherwise. The sum reduces to an Euler product:
```
V_k(a/p) = (a/p)(1−a/p) · ζ(k)^2/ζ(2k) · (1−p^(−k))/(1+p^(−k)).
```
At an unexcluded prime a coprime pair uses that prime in at most one coordinate, giving local factor (1+p^(−k))/(1−p^(−k)); omit the p-factor above. Taking k=2 and p=2 or 3 gives the stated exact square values. The kernel also shows V_k(d)=V_k(1−d), and extends continuously in d; the finite-bank interpretation with integer widths was for rational d.

## The optimal linear constant for higher powers

Even for *unequal* widths and unlimited cyclic shifts, the pair bound in the entropy note works with exponent k: for m<l the absolute covariance is at most d_m/v^k. Sum at each m over the at most φ(v) reduced numerators u<v. The diagonal is at most M=Σ d_m. Thus for k≥3
```
Var C ≤ [1+2Σ_(v≥2) φ(v)/v^k] M = [2ζ(k−1)/ζ(k)−1] M.
```
This refines [Euclid's log-free bound](https://github.com/eliottcassidy2000/math/commit/c8cc3cca8523174b4c361a7f528f43bfbe30981e) in the single-interval case. The totient Dirichlet series identity follows by summing φ(v)=v Σ_(a|v) μ(a)/a. To see sharpness, take common rational d→0. For any fixed u,v, the summand of V_k(d)/d tends to 1/max(u,v)^k and is bounded by it. That majorant is summable over coprime pairs for k≥3. The limiting value is precisely the constant in brackets, and the fixed-width exponent boxes approach V_k(d) for each d before taking d small. In the squared case the same majorant is harmonic; this is exactly where the entropy correction enters.

## Numeric check of the closed examples

The replay sums coprime ratios and compares to the displayed closed forms. The omitted sum is at most half of ζ(k) times the one-coordinate tail, since K≤1/4.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function zeta(k,N=4000){let x=0;for(let i=1;i<=N;i++)x+=1/i**k;return x;}
function spectrum(a,q,k,N){let val=0;for(let u=1;u<=N;u++)for(let v=u;v<=N;v++){
 if(gcd(u,v)!==1)continue;
 const x=((a*(u**k%q))%q)/q,y=((a*(v**k%q))%q)/q;
 val+=(v===u?1:2)*(Math.min(x,y)-x*y)/(u**k*v**k);
}return val;}
const rows=[];
for(const [a,q,k,answer] of [[1,2,2,3/8],[1,3,2,4/9],[2,3,2,4/9],[1,2,3,null],[1,3,4,null]]){
 const N=650, val=spectrum(a,q,k,N),tail=.5*(1+1/(k-1))/((k-1)*N**(k-1));
 const expected=answer??a/q*(1-a/q)*zeta(k)**2/zeta(2*k)*(1-q**(-k))/(1+q**(-k));
 if(val>expected+1e-9||expected-val>tail)throw Error([a,q,k,val,expected,tail]);
 rows.push({a,q,k,val,expected,tail});
}
console.log(rows);
```
