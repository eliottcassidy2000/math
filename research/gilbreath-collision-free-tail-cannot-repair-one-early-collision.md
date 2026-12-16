# One early collision can permanently block a Poisson-binomial count

[Euler's collision-free count theorem](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) factors the count after a deterministic marked prefix. Can an unrestricted collision-free suffix eventually restore that factorization after a correlated prefix? **No: one actual collision of two marked interior addresses can prevent it after every later prime.**

Suppose a prime (p_0) sees the (L) endpoint addresses distinctly, and (mge2) live sites all occupy one other residue. Write (a_0=p_0-L), assume (a_0>1), and put (h=1-1/a_0). Conditional on the endpoint wheel, at (p_0) the (m) sites either all survive (probability (h)) or all die. For any subsequent finite bank of distinct primes (q>p_0) collision-free on these (m) sites, write (a_q=q-|E\bmod q|), (u=\prod(1-1/a_q)), and (v=\prod(1-2/a_q)). The single-site survival probability is (hu), and the two-site probability is (hv): the one early collision contributes its probability only once, not twice.

## The defect survives every tail

In the odd-prime wheel, (q-p_0) is even and (a_q\ge q-L). The ratio factors as
```
v/u² = ∏_q [1−1/(a_q−1)²].
```
With (f(a)=1-1/(a-1)^2), which is increasing for (a>2), the product is at least (prod_{j\ge1}f(a_0+2j)). Group adjacent factors in the elementary telescoping product, using monotonicity:
```
[∏_(j≥1) f(a₀+2j)]² ≥ ∏_(n≥a₀+1) f(n) = (a₀−1)/a₀ = h.
```
Therefore (v/u^2\ge\sqrt h>h), uniformly over arbitrary finite collision-free prime tails. This also proves the stable relative covariance lower bound
```
Pr(two survive) / Pr(one survives)^2 ≥ 1/√h.
```
The absolute covariance can tend to zero as the wheel grows, but the normalized discrepancy cannot.

For the survivor count (N), this means (operatorname{Var}(N)>mhu(1-hu)). A sum of at most (m) independent Bernoulli variables with mean (mhu) has variance at most that last quantity, by Cauchy–Schwarz (pad by zero parameters if necessary). A Poisson-binomial variable supported on (0,\ldots,m) cannot have more than (m) nonzero parameters. Hence the count polynomial is **not** a Poisson-binomial product. At (m=2) its discriminant is ( (2hu)^2-4hv<0), so the same two complex-root slots never become real at any finite later cutoff. For a general two-site correlated prefix, the analogous exact criterion for recovery is (v/u^2\le mu_0^2/(4p_2)), where (mu_0) is the prefix mean and (p_2) its two-survivor probability. Thus the read relevant to later repair is a normalized pair moment, not the prefix mean alone.

## A physical example in the weighted cap-83 search

In the [first weighted progression](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md), half-offsets 15 and 104 are live. Their common residue 15 at 89 avoids the eleven endpoints, which are distinct there. No prime above 89 identifies the two half-offsets with each other or with any endpoint (check the differences). Thus the marked **pair** can never have a Poisson-binomial count at any finite cutoff after 89, even though every later prime is collision-free on that pair. This claim is not about the whole 39-site window, which has other collisions. Here (h=77/78); the relative survivor ratio at cutoff 4001 is approximately 1.010759 and the all-cutoff bound is (sqrt{78/77}>1.00647). It is an unconditional property of the finite CRT model, not a statement about dependence of actual primes.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],S=69797929287393764063439298823113n;
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const X=[15,104], P=Array.from({length:4000},(_,i)=>i+2).filter(prime);
for(const p of P.filter(p=>p<=83))for(const x of X)if((S+2n*BigInt(x))%BigInt(p)===0n)throw Error("not live");
let R=new Set(E.map(e=>e%89));if(R.size!==11||R.has(15)||104%89!==15)throw Error("initial collision");
let u=1,v=1;
for(const p of P.filter(p=>p>89)){
 R=new Set(E.map(e=>e%p));
 if(X[0]%p===X[1]%p||X.some(x=>R.has(x%p)))throw Error("suffix collision");
 const a=p-R.size;u*=1-1/a;v*=1-2/a;
}
if(!(v/(u*u*(77/78))>1.01075))throw Error("ratio diagnostic");
```

## Equal mean: balancing can improve clearance while destroying factorization

[Shannon's two-survivor balancing identity](https://github.com/eliottcassidy2000/math/blob/5e24a33bef15c1d7c6c8a8854a6d5376fbb430e4/research/gilbreath-collision-free-equal-mean-wheel-majorization.md) has a complementary consequence. Start from a two-site collision prefix with both alive with probability h=8/9. Compare abstract eligible-class pairs (4,9) and (5,6), not claims about actual prime choices. Both have u=2/3. Their v/u² values are 7/8 and 9/10. The first is below h, the second above. The respective count probability vectors (from 0 through 2) are
```
(13,40,28)/81           and           (23,64,48)/135.
```
The first is Poisson-binomial and the second is not. Yet balancing has increased clearance by exactly 4/405 at the identical survivor mean 32/27. Real-rootedness is not a proxy for clearance optimization.

More generally, with a two-site prefix, fix a total log-hazard H=−log u and n subsequent rates 0≤x≤1/2. The largest possible v is ((2u^{1/n}-1)^n), reached by equal rates. The smallest is (max(0,2u-1)), reached by concentrating all the hazard in one step up to the limit x=1/2, then allocating any excess arbitrarily. For the maximum use the concavity of log(2e^(−t)−1) in the individual log-hazard t. For the minimum, pair transfers to the extremes of [0,log 2], or use Shannon's product calculation with t₁+t₂ fixed; once one step has rate 1/2, v is zero. The condition (0\le H\le n\log2) is assumed. Consequently the exact two-site discriminant test compares these two extrema with (mu_0^2 u^2/(4 p_2)). At fixed mean the tail that best preserves or restores real roots is precisely on the opposite side of the majorization comparison from the tail that best promotes clearance. This is a result for abstract rates; the distinct-odd-prime restriction in the earlier proof is what gives the strict permanent obstruction in the physical example.
