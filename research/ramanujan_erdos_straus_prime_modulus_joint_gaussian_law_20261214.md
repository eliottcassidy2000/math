# Prime-modulus Type II hits and ordinary doubles have independent Gaussian fluctuations

Fix m≥4, and use only rows Y≤K for which q=mY−1 is prime. Let A(K) count such rows with at least one Type II witness, and B(K) count such rows with an **ordinary** doubled residue (a base-level pair from the inverse Pell ladder). These are row counts. A row counted by B is also counted by A. First work with a compatible Haar-random unit P; for actual primes p uniformly chosen in (X,2X], use the same row definitions with the ordinary ordering condition. This is a law for a restricted subbank, not for the full Type II count, and does not imply a witness for every prime.

**Theorem.** Write μ_A(K), μ_B(K) for the exact Haar means. Then
```
μ_A(K) ≍_m (log K)²,
μ_B(K) ~ C_m log K,
C_m = (1/φ(m²)) ∏_(ℓ prime, ℓ∤m) (1+1/(ℓ(ℓ−1))).
```
Each count satisfies its strong law under Haar measure, normalized by its respective mean. Moreover
```
((A−μ_A)/√μ_A, (B−μ_B)/√μ_B)
```
converges in law and in all fixed moments to two independent standard normal variables. The same joint convergence, centered at the same exact Haar means, holds for actual prime inputs whenever K→∞ and K=X^{o(1)}. One can condition the input on any one fixed reduced progression without changing these conclusions. The exact first-hit centering is retained; no unknown leading constant is substituted for μ_A.

## Independent rows, nested observations
The [prime-modulus first-hit bank](https://github.com/eliottcassidy2000/each-problem/blob/2770f9ca4932ea5a9400e5d7c16f3c7e90f78b0e/erdos-242/prime-modulus-first-type-ii-hit-law.md) uses distinct primes q. Therefore the row observations under Haar measure are independent across q by CRT. A first-hit event is membership in the image of the divisors of Y² under u→−mu mod q. The [at-most-two theorem](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) gives between τ(Y²)/2 and τ(Y²) first-hit classes. By the [ordinary Pell classification](https://github.com/eliottcassidy2000/math/blob/c5cd1f11f61976690ffe96e958d16a29a2f56cbd/research/erdos_straus_all_double_rows_pell_ladder_erdos_20261214.md), when Y=mN the ordinary event has exactly τ(N) classes −mg, g|N, and otherwise has none. Divide these class counts by q−1 for row probabilities a_q,b_q. The ordinary event is a subset of the first-hit event.

## The ordinary mean is a Titchmarsh divisor sum in one progression
Set M=m² and β_M=∏_(ℓ∤M)(1+1/(ℓ(ℓ−1))). We claim
```
Σ_(q≤t prime, q≡−1 mod M) τ((q+1)/M) ~ (β_M/φ(M)) t.
```
Here is a hyperbola proof using [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346) and Brun–Titchmarsh, following the classical [Titchmarsh divisor method](https://doi.org/10.1016/j.aim.2021.108076). Count twice the divisors d≤√((q+1)/M), correcting the square cases by O(√t). Truncate at D=√t/(log t)^C with C sufficiently large. The tail D<d≤√((t+1)/M) is O_M(t log log t/log t) by Brun–Titchmarsh at modulus Md, since
```
Σ_(d≤v) 1/φ(Md) = (β_M/φ(M)) log v + O_M(1).
```
Indeed 1/φ(Md)=(1/(φ(M)d)) Σ_(e|d,(e,M)=1) μ²(e)/φ(e), and the expansion has summable coefficients μ²(e)/(eφ(e)) even after multiplying by log e. In the truncated part the lower bound q≥Md²−1 can be dropped at total cost O_M(D²): all such subtractions lie below MD², and Brun–Titchmarsh uniformly there for modulus Md, d≤D, costs O_M(D²/(φ(Md)log D)) per d. Now apply Bombieri–Vinogradov to the truncated progression sum to replace counts by Li(t)/φ(Md), with o(t) total error. Since 2 log D is asymptotic to log t, the claim follows. Partial summation with weight 1/(q−1) gives μ_B(K)∼C_m log K.

## For first hits, the two-sided scale suffices
On t<q≤2t, summing τ(Y²) over q=mY−1 prime gives order t log t. For the upper bound use τ(Y²)≤d₃(Y): in a factorization ordered a≤b≤c, the product d=ab is O_m(t^(2/3)). Each d is used at most τ(d) times, and the q's lie in the progression −1 mod md. Brun–Titchmarsh bounds the total by
```
O_m((t/log t) Σ_(d≪_m t^(2/3)) τ(d)/φ(md)) = O_m(t log t).
```
The harmonic totient sum is O_m(log² t) by expanding d/φ(d) as above and using τ(eh)≤τ(e)τ(h). For the lower bound use τ(Y²)=Σ_(d|Y)2^ω(d) and open only d≤t^(1/4). The main term is at least a positive constant times (t/log t)log² t, since Σ_(d≤D)2^ω(d)/d≫log² D by expanding 2^ω(d)=Σ_(e|d)μ²(e). To keep weights bounded before applying Bombieri–Vinogradov, retain only weights ≤(log t)^C. The discarded harmonic main-term mass is O_m(log^(5−C)t), since 4^ω(d)≤d₄(d), and d/φ(d)≪log(2d). Choosing C large and then a stronger Bombieri–Vinogradov log saving justifies this truncation. The at-most-two fiber bound passes the resulting order to first-hit classes. Summing the weighted dyadic blocks proves μ_A(K)≍_m log² K.

## Joint fluctuations and transfer to actual primes
The correction sums Σ a_q², Σ b_q² and Σ a_q b_q converge: pointwise τ(Y²)²≤d₉(Y), with summable d₉(Y)/Y². One way to see the inequality is τ(Y²)≤d₃(Y); at each prime, a pair of allocations of its exponent into three boxes is realized as the row/column sums of a nonnegative integral 3×3 array, so d₃(Y)²≤d₉(Y). Hence Var A=μ_A+O(1), Var B=μ_B+O(1), and Cov(A,B)=μ_B+O(1), from nesting at each q. The normalized covariance tends to zero. The bounded independent row increments have maximum normalized size tending to zero, so the joint centered moment generating functions tend near the origin to that of independent standard normals (expand each row factor to second order). This gives all fixed moments too. Chernoff bounds on each count, at successive values where its mean first crosses an integer, are summable and interpolate by monotonicity. That gives both strong laws.

For an actual-prime mixed moment of fixed degree r, expand it over tuples of at most r distinct row primes. Repetitions reduce by indicator idempotence and the fact that a product of the ordinary and first-hit indicators on one row is the ordinary indicator. Each tuple gives reduced residue classes modulo Q=∏q, with a number of classes at most the product of the τ(Y²) weights. Since K=X^{o(1)}, for each fixed r we have Q≤(mK)^r≤X^(1/4) eventually; also p>mK² throughout (X,2X], so ordering is automatic. Split tuples at row weight (log X)^C. Light tuples have total CRT class multiplicity per modulus at most r! times a fixed factor depending on r times (log X)^(Cr), because the product determines the set of row primes. Bombieri–Vinogradov gives their aggregate probability error O_(r,T)(log X)^(-T) for arbitrary T upon using a strong enough log saving. For tuples containing a heavy row, both Haar and prime probabilities have an upper bound by a fixed multiple of the product of row weights divided by ∏(q−1), using CRT or Brun–Titchmarsh at Q≤X^(1/4). The heavy weighted mass is
```
≪ (log X)^(-C) Σ_(Y≤K) τ(Y²)²/Y
≪ (log X)^(-C)(1+log K)^9.
```
The other factors have polylogarithmic total mass. Increasing C makes the discarded total O_(r,T)(log X)^(-T) too. Thus all fixed raw moments agree to an error smaller than any desired inverse log power; centering and scaling by the polylogarithmic means preserves moment convergence. For a fixed reduced progression on the input, ignore its finitely many row primes, and append the fixed modulus to Q for all other tuples. CRT, Brun–Titchmarsh and Bombieri–Vinogradov give the same argument after the fixed normalization. The omitted finitely many indicators vanish after scaling.

This complements the [two all-row mean scales](https://github.com/eliottcassidy2000/math/blob/547dd16fea9a1021d70a25e44fa8b1814ad34f12/research/erdos_straus_type_ii_haar_mean_two_logarithmic_scales_20261214.md). Their log³/log² means are not the means of this independent prime-modulus subbank. No concentration statement for the full all-row bank is made.

## Finite independence replay
The replay compares the exact joint CRT distribution with the convolution of the independent three-outcome row distributions. It is a check of the finite incidence model, not evidence in place of the analytic limit argument.

```js
function gcd(x,y){while(y)[x,y]=[y,x%y];return x;}
function mod(x,q){return ((x%q)+q)%q;}
function need(x){if(!x)throw Error("certificate");}
const m=4,Q=[3,7,11,31,47],modulus=Q.reduce((a,b)=>a*b,1);
const marked=Q.map(q=>{
 const Y=(q+1)/m,A=new Set(),B=new Set();
 for(let u=1;u<=Y*Y;u++)if(Y*Y%u===0)A.add(mod(-m*u,q));
 if(Y%m===0){const N=Y/m;for(let g=1;g<=N;g++)if(N%g===0)B.add(mod(-m*g,q));}
 need([...B].every(x=>A.has(x))&&!A.has(0));return {q,A,B};
});
let E=new Map([["0:0",1]]);
function add(M,k,n){M.set(k,(M.get(k)||0)+n);}
for(const {q,A,B} of marked){
 const F=new Map();for(const [key,n] of E){
  const [h,d]=key.split(":").map(Number);
  add(F,key,n*(q-1-A.size));add(F,(h+1)+":"+d,n*(A.size-B.size));
  add(F,(h+1)+":"+(d+1),n*B.size);
 }E=F;
}
const F=new Map();let unit=0;
for(let p=1;p<modulus;p++)if(gcd(p,modulus)===1){
 let h=0,d=0;for(const {q,A,B} of marked){if(A.has(p%q))h++;if(B.has(p%q))d++;}
 add(F,h+":"+d,1);unit++;
}
for(const k of new Set([...E.keys(),...F.keys()]))need((E.get(k)||0)===(F.get(k)||0));
console.log({modulus,unit,statistics:marked.map(({q,A,B})=>[q,A.size,B.size])});
```
