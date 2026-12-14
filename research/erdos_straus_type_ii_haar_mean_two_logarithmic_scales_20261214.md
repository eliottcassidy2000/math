# Two sharp mean scales for short Type II witnesses

**Scope.** Fix m≥4 and let the input residue be Haar-uniform in the profinite units. Equivalently, first fix K and take the limiting distribution of primes as p tends to infinity; the exact ordering is automatic for p>mK². We do not take a joint K,p limit here. Let W_m(K) be the number of short Type II witnesses, and B_m(K) the number of rows with two witnesses. Then
```
E W_m(K) ~ C_m (log K)^3,
C_m = (1/(m π²)) product_(ell prime, ell∤m) (1 + 1/(ell(ell+1))).

E B_m(K) ~ D_m (log K)^2,
D_m = (1/(2m²)) product_(ell prime, ell∤m) (1 + 1/ell²).
```
The errors are respectively O_m(log²(2K) log log(3K)) and O_m(log(2K) log log(3K)). For numerator 4 the coefficients are about 0.02971098 and 0.03799544. This separates a typical-count question from the [sharp linear extremal count](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md). These are first moments, not a concentration theorem or proof for each prime.

## Exact finite-window expectations

Each divisor u of Y² determines one residue −u/Y modulo mY−1, a unit. The unit measure is uniform at that modulus. Therefore, counting witnesses even when two share a residue,
```
E W_m(K) = sum_(Y≤K) τ(Y²)/φ(mY−1).
```
For ordinary double rows use Y=mU. In the [inverse Pell classification](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md) each g|U gives exactly one doubled class, so the ordinary double mean is
```
sum_(U≤K/m) τ(U)/φ(m²U−1).
```
Nonordinary doubles contribute O_m(1) to the mean by [the convergent exceptional density series](https://github.com/eliottcassidy2000/math/blob/43dc90d37c6496d0f020073fd9f0227c67cbb389/research/erdos_straus_pell_fiber_divisor_summatory_and_haar_tail_20261214.md). No independence of rows is used in any of the expectations.

## The shifted totient multiplier

For integer M≥2 define R_M(n)=(Mn−1)/φ(Mn−1). The identity
```
R_M(n) = sum_(q|Mn−1) μ²(q)/φ(q)
```
turns weighting by R_M into unit progression sums. For a unit class a mod q, put f_q=φ(q)/q. The harmonic sum over indices coprime to q is f_q log x+O(log²(2q)), uniformly for x≥1: use Möbius inversion, σ_−1(q)≤1+log q, and floor errors. Applying the harmonic sum once or twice, and counting the last factor in its unique class, gives
```
sum_(n≤x, n≡a mod q) τ(n)
  = (x/q) f_q log x + O(x + (x/q)log²(2q)),

sum_(n≤x, n≡a mod q) d_3(n)
  = (x/(2q)) f_q² log² x
    + O(x log(2x) + (x/q)log(2x)log²(2q)).
```
For the second formula use the exact identity
`sum_(u≤x,(u,q)=1) log(x/u)/u = integral_1^x H_q(t) dt/t`.
The errors from rounding the last factor count are (O(x)) and (O(x\log(2x))) respectively.

The identity τ(n²)=sum_(d²|n) μ(d) d₃(n/d²) follows by the Euler factors or the series ζ(s)³/ζ(2s). In a unit class only (d,q)=1 occurs. For the second formula above, replacing d₃ by τ(n²) therefore multiplies the main coefficient by
```
ζ(2)^(-1) product_(ell|q)(1−ell^(-2))^(-1).
```
The same error size suffices: summation of d^(−2)(1+log² d) is finite, and the tail beyond √x is harmless.

For uniform control of the q-tail, sort the factors of d₃(n) by their largest; the product of the two smaller ones is ≤x^(2/3). Count the largest in its unit class, giving the upper bound O(x log²(2x)/q + x^(2/3) log(2x)). For τ use the smaller factor ≤√x, obtaining O(x log(2x)/q + √x). We may also use τ(n²)≤d₃(n) prime by prime. Finally ∑_(q≤t)1/φ(q)≪log(2t), by expanding q/φ(q) with the same divisor identity and the convergent product ∏(1+1/(ell(ell−1))). Dyadic summation gives ∑_(q>Q)1/(qφ(q))≪log(2Q)/Q. Thus split the R_M expansion at Q=log²(3x): the large moduli and rounded tails are below the errors stated next, and the small-modulus rounding losses sum to O(x log(2x)log log(3x)) or O(x log log(3x)). The remaining log² q terms have summable weights 1/(qφ(q)).

Multiplying the fixed-q main terms by μ²(q)/φ(q) and summing only (q,M)=1 gives
```
sum_(n≤x) τ(n²)R_M(n)
  = x log² x/(2ζ(2)) product_(ell∤M)(1+1/(ell(ell+1)))
    + O_M(x log(2x)log log(3x)),

sum_(n≤x) τ(n)R_M(n)
  = x log x product_(ell∤M)(1+1/ell²)
    + O_M(x log log(3x)).
```
For the first product, the one-prime coefficient simplifies exactly to ((ell-1)ell^{-3}(1-ell^{-2})^{-1}=1/(ell(ell+1))). Partial summation against (1/(Mn-1)) divides the leading coefficient by (3M) or (2M), respectively. Apply the first formula at M=m and the second at M=m²; this proves both displayed means with the claimed errors.

For a distinct successful row, two witnesses contribute only one hit. Hence the difference between the expected number of witnesses and the expected number of distinct hit rows is exactly the double-row mean, of order log² K. The means by themselves give no uniform lower bound over input primes; a special CRT residue can still give zero hits throughout an arbitrary finite window.

## Replay of finite CRT identity and illustrative sums

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function sieve(n){const sp=new Uint32Array(n+1),f=Uint32Array.from({length:n+1},(_,i)=>i);
 for(let p=2;p<=n;p++)if(!sp[p])for(let j=p;j<=n;j+=p){if(!sp[j])sp[j]=p;f[j]-=f[j]/p;}
 return {sp,f};}
function tau(n,sp,t){let z=1;while(n>1){const p=sp[n];let e=0;while(n%p===0){n/=p;e++;}z*=t*e+1;}return z;}
function divisors2(n,sp){let z=[1];while(n>1){let p=sp[n],e=0;while(n%p===0){n/=p;e++;}let a=z.slice();for(let i=1,b=p;i<=2*e;i++,b*=p)for(let v of a)z.push(v*b);}return z;}
const K=200000,m=4,{sp,f}=sieve(m*m*K+1);
for(let k=1;k<=5;k++){
 let L=1;for(let y=1;y<=k;y++){let d=m*y-1;L=L/gcd(L,d)*d;}
 let num=0,den=0;for(let p=1;p<L;p++)if(gcd(p,L)===1){den++;
  for(let y=1;y<=k;y++){let d=m*y-1;for(let v of divisors2(y,sp))if((v+p*y)%d===0)num++;}
 }
 let exact=0;for(let y=1;y<=k;y++)exact+=den*tau(y,sp,2)/f[m*y-1];
 if(num!==exact)throw Error("CRT mean");
}
let all=0,base=0;for(let y=1;y<=K;y++)all+=tau(y,sp,2)/f[m*y-1];
for(let u=1;m*u<=K;u++)base+=tau(u,sp,1)/f[m*m*u-1];
let c=1/(m*Math.PI**2),b=1/(2*m*m);
for(let p=2;p<=m*K;p++)if(sp[p]===p&&m%p){c*=1+1/(p*(p+1));b*=1+1/(p*p);}
console.log({K,all,base,leadingAll:c,leadingOrdinaryDoubles:b});
```

## Archive crossings

- [Elliptic attachment: don't promote a formally projected point to an actual branch](https://github.com/eliottcassidy2000/math/blob/10665a5a758fe49c2bf907fdb16d75cd75b0d0ff/01-canon/theorems/THM-4016-sharp-five-by-five-elliptic-attachment-nontorsion.md)
- [Collatz and Lonely Runner: shared character-sum window structure](https://github.com/eliottcassidy2000/math/blob/7d53c152fa0919aad6b29b3fac4ddbd71abcd5a9/05-knowledge/results/collatz_lrc_relations_20260930.md)
- [Chan–Pak factored star seam: factor a count without forgetting the marked intercept](https://github.com/eliottcassidy2000/math/blob/2a22687890756aaf2e22f787c3ab66f2a405b029/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/STAR_SEAM_PRODUCT.md)
