# Erdős #699: where the exceptional reduced denominators can hide

Keep the reduced denominator c of j/n=b/c instead of summing over it immediately. There are two different worst scales for the known row bounds:

* The growing-index smooth moment is worst near **c=X^(2/3)**. For c≤sqrt(X) it has coefficient **1**, rather than 2/3.
* The fixed-index modular-root count is worst near **c=X^(3/4)**. Outside a multiplicative power window of that scale it saves a power over X^(1/4).

These are localization bounds on the **remaining exceptional rows**, not assertions that a miss exists near either scale. A miss below means no shared prime strictly greater than i, with 3≤i<j≤n/2 and X≤n<2X. [Conjectures.io problem](https://conjectures.io/problems/erdos699-erdos-699).

## Growing-index denominator windows

For each fixed 0≤a≤b≤1, restrict to misses with X^a≤c≤2X^b and i≤y. Let v=log X/log y, where y→∞ and log y=o(log X). The exceptional row proportion is
```
O_epsilon(exp(-(gamma-epsilon) min(log X, v log v))),
gamma = min(1, max(2/3, a, 2-2b)).
```
If log y≥(1+eta)log v, the exponent can be written -(gamma-o(1))v log v. For y=(log X)^A, c≤sqrt(X) thus leaves at most X^(1−min(1,1/A)+o(1)) rows simultaneously across the indicated indices and reduced denominators.

Indeed factor n−k=u_k v_k into its i-smooth and i-rough parts, for k=0,1,2. The [whole-power cubic constraints](https://github.com/eliottcassidy2000/math/commit/1a791c69082d221e4a2bbf1929db9e85c8bc88f4) give c|u₀, v₁|b(c−b), and v₁v₂|b(c−b)(c−2b). If c=2, b=1 and v₁=1, so the smooth product is at least n−1. Otherwise put S=m₀m₁m₂ where m_k is the y-smooth part of n−k. The nonzero cubic gives
```
S >= c,       S >= (n−1)(n−2)/c²,       S³ >= (n−1)(n−2).
```
For the second inequality keep the independent factor m₀≥c while bounding m₁m₂ from the cubic. The third follows from c³m₁m₂≤S³. On the stated c-window these give S≫X^gamma. In particular misses outside [X^(2/3−delta), X^(2/3+delta)] gain at least delta in the exponent coefficient, capped by 1.

Apply [Ramanujan's truncated three-shift moment](https://github.com/eliottcassidy2000/math/commit/bebe0f50ad5a493af9a39ccd08ecf4f8bff0bcfa) with the stronger marked threshold Z comparable to min(X^gamma,X/y). Select factors until the smooth product first crosses Z, so the selected product is ≤X. Positive divisor expansion with weight g_beta(p^k)=p^(k beta)−p^((k−1)beta) then bounds the proportion by O(Z^(−beta)H_y(beta)^3), where H_y is the normalized Euler product in that proof. A compatible tuple has lcm at least half the product because its moduli divide three consecutive numbers. Since log Z=(gamma-o(1))log X, the same beta optimization proves the claimed marked bound. No independence of the shifted smooth parts is assumed.

## Fixed index: a different denominator envelope

For fixed i≥3 and c in a dyadic shell [C,2C], the number of exceptional rows is
```
O_i((1+log X)^(3 pi(i)-1) * (1 + min(C/sqrt(X), X/C))).
```
For c>2, fix c,u₁,u₂ and put U=u₁u₂. The modular-root proof gives O_i(c³U/X²) rows: d=b(c−b)(c−2b)/(v₁v₂) is a positive integer at most a constant times c³U/X², and 2d≡2Ub³ mod c. At fixed d there are O_i(1) unit roots b, since c is i-smooth and gcd(c,U)≤2; after bounded gcd cancellation the unit cube map has bounded kernel at each of the finitely many primes. The exact quadratic equation d(n−1)(n−2)=Ub(c−b)(c−2b) allows at most one positive n per b. The competing CRT bound is O(X/(cU)+1). The geometric mean of c³U/X² and X/(cU) is c/sqrt(X), while the second term alone is at most X/c. This gives the envelope after adding the rounding term. In one shell there are O_i((1+log X)^(pi(i)−1)) smooth c-values (fix all but one prime power); each u-value has O_i((1+log X)^pi(i)) options. The midpoint case c=2 costs only O_i((1+log X)^pi(i)) rows directly.

Consequently for 0<delta≤1/4, misses with c outside [X^(3/4−delta), X^(3/4+delta)] occur in at most O_i((1+X^(1/4−delta))(1+log X)^(3 pi(i))) rows. In particular c≤sqrt(X) costs only a polylogarithmic number of rows at fixed i. These envelopes use different resources. Comparing their two balancing scales does not show that either is sharp.

## Archive draws

* [Beat-denominator localization](https://github.com/eliottcassidy2000/math/commit/11065889fa9e09829f2107bee4afca2bf3a15362): retain a marked denominator until after balancing the error.
* [Rare fixed-late-denominator heights](https://github.com/eliottcassidy2000/math/commit/1dc5bdbecf89e51fcf30a5fd748aee6f32f22f10): a maximum across layers can hide much better estimates away from the maximizing layer.
* [Discrete Bonferroni moment certificate](https://github.com/eliottcassidy2000/math/commit/04a09c0abf412e436bf61a1cd77d6fe1f45c85a6): keep nonnegative contributions when cutting a certificate off at a finite budget. These are method analogies, not transfers from the original problems.

## Exact replay

473,145 finite binomial comparisons, the necessary inequalities on 684 relaxed survivors, and 589,383 envelope comparisons.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const N=450,primes=[];
for(let p=2;p<=N;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
function split(n,i){let u=1;for(const p of primes){if(p>i)break;while(n%p===0){n/=p;u*=p;}}return [u,n];}
let exact=0,miss=0,relaxed=0,critical=0;
for(let n=8;n<=N;n++){
 const row=[1n];for(let j=1;j<=n/2;j++)row.push(row[j-1]*BigInt(n-j+1)/BigInt(j));
 for(let i=3;i<=Math.min(12,Math.floor(n/2)-1);i++){
  const [u0,v0]=split(n,i),[u1,v1]=split(n-1,i),[u2,v2]=split(n-2,i),U=u1*u2,H=u0*U;
  const B=primes.filter(p=>p>i&&p<=n&&row[i]%BigInt(p)===0n).map(BigInt);
  for(let j=i+1;j<=n/2;j++){
   exact++;
   const g=gcd(j,n),b=j/g,c=n/g,L=b*(c-b)*(c-2*b);
   const compatible=u0%c===0&&b*(c-b)%v1===0&&L%(v1*v2)===0;
   const fails=B.every(p=>row[j]%p!==0n);
   if(fails){miss++;if(!compatible)throw Error('necessary constraints');}
   if(!compatible)continue;
   relaxed++;
   if(c===2){if(v1!==1)throw Error('midpoint');continue;}
   critical++;
   const d=L/(v1*v2),Q=(n-1)*(n-2);
   if(H<c||H*c*c<Q||H**3<Q||d*Q!==U*L||gcd(c,U)>2||(2*d-2*U*b**3)%c!==0)throw Error([n,i,j,c,d]);
  }
 }
}
let algebra=0;
for(let x=8;x<=256;x++)for(let c=2;c<=2*x;c++)for(const u of [1,2,4,9,25,49,100,256,4096]){
 const A=c**3*u/x**2,B=x/(c*u);
 if(Math.min(A,B)>Math.min(c/Math.sqrt(x),x/c)*(1+1e-12))throw Error('two balances');
 algebra++;
}
({exact,miss,relaxed,critical,algebra});
```
