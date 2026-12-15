# Several actual offsets beat one offset: translated full-square tables and a cycle obstruction

Extend the [full-square O(sqrt H) sieve](https://github.com/eliottcassidy2000/math/blob/8029a6736d7184ce02c7f95d030463c9b96f5a33/research/fermat-offset-full-square-table-large-sieve.md). Fix any s distinct integer shifts t_1,...,t_s, with s>=1. Let D=F_n=M²+1 as in the Fermat orientation problem. The number of integers h in **any** interval of length H>=2 for which **every** D−(h+t_i−M)² is an integer square is

    O_(t_1,...,t_s)( H^(1/2^s) ),

uniformly over all n>=2 and all interval origins. In particular two different translated offsets give O(H^(1/4)), and three give O(H^(1/8)). This is about simultaneous distinct offsets on one Fermat rung, not about forcing a second orientation or counting an arbitrary Collatz trajectory.

## 1. The root graph supplies the missing independence test

Work at an odd prime p>s with p not dividing D or any nonzero t_i−t_j. Choose a square root sqrt(D) in the algebraic closure. Regard each quadratic as an unordered edge on its two roots M−t_i±sqrt(D). All edges have the same marked difference 2sqrt(D), up to orientation. In the additive group of characteristic p, any nonzero difference has order p; hence the full graph of this step is a union of cycles of length p. Our edges are distinct and, there being fewer than p, they form a forest. **Shared roots are allowed**: a path of two or more edges is not itself a collision of the entire square test. Any nonempty subfamily has a vertex of odd degree. Thus the corresponding product of quadratics is not a square up to a constant.

By the [quadratic Weil bound](https://assets.press.princeton.edu/chapters/i9766.pdf#page=2), reducing modulo squares if some roots are repeated, each nonempty character product has complete sum O_s(sqrt p). Expand the product of the s indicators (1+chi(f_i))/2 and correct the at most 2s rows with a zero. The joint row count is

    nu_s(p) = p/2^s + O_s(sqrt p).

This argument is a literal degree-two finite-cycle test from the marked multiplication-table roots, not an independence heuristic. It also explains why feeding both signed /6 labels of the **same** h gives no extra logarithm: they relabel the same edge. The reflected wing 2M−h likewise gives the very same square. A different, fixed translation h+t gives a distinct edge. The forest proof is deliberately not a claim that arbitrary affine Collatz words of distinct slopes give forests.

## 2. The larger sieve gives the stronger power bound

For an H-interval and allowed counts nu_s(p), Gallagher's larger sieve gives

    |A| <= [sum_good(p<=Q) log p − log H] /
           [sum_good(p<=Q) (log p)/nu_s(p) − log H]

when the denominator is positive (one can replace H by H+1 for rounding). Indeed count prime divisors of all differences between distinct offsets in A; each difference has absolute value at most H, and Cauchy–Schwarz lower-bounds the pairs agreeing at p by the square of the population divided by nu_s(p), minus the diagonal. This yields the displayed inequality. The PNT is not needed for the numerator, only Chebyshev. The ordinary prime harmonic sum with log weight is log Q+O(1). At large good p the local estimate above gives 1/nu_s(p)=2^s/p+O_s(p^(−3/2)); the error sums absolutely with the log weight. The omitted fixed primes cost a constant depending on the shifts. The extra omission at p|D costs uniformly

    sum_(p|D) (log p)/p <= log D / (2^(n+1)+1) = O(1),

by the exact doubling order. Therefore the denominator is 2^s log Q − log H + O_(t_i)(1). Choose Q = C_(t_i) H^(1/2^s) with a sufficiently large fixed C; the denominator is bounded below by a positive constant, and the numerator is O(Q). This is the stated power bound. [Shannon's concurrent cross-rung observation](https://github.com/eliottcassidy2000/math/blob/39a7c750296f4a9d90939ec322e7b05169c389f9/research/fermat-offset-whole-square-larger-sieve-and-dyadic-phases.md) uses the same larger-sieve principle on a different family. Here all quadratics are on **one rung** and their shifted roots may genuinely overlap; the additive-cycle argument above is what prevents a square product.

## 3. A secondary ordinary large-sieve bound

Let K=2^s−1. For all sufficiently large good p, the [Montgomery large-sieve weight](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) is

    (p−nu_s(p))/nu_s(p) >= K − C_s/sqrt p > 0.

If any p has no admissible row the target set is empty, and the theorem is automatic. Otherwise, initially ignore only the fixed small primes and primes dividing a difference of shifts. Put a(p)=K−C_s/sqrt p on the remaining primes and zero on those fixed exceptional primes; extend multiplicatively on squarefree numbers and set a(p^j)=0 for j>=2. Its Dirichlet series is zeta(s)^K J(s); the Euler factors defining J converge absolutely for Re(s)>1/2, since the linear error is O(p^(−1/2)) and the higher terms are O(p^(−2 Re(s))). In particular J(1)>0. Convolving with the usual K-fold divisor function gives

    sum_(q<=Q) a(q) ~ [J(1)/(K−1)!] Q (log Q)^(K−1).

For completeness the elementary leading term of the divisor sum and absolute convergence of J at 1 suffice: dominate each convolution term by O_K((Q/d)(1+log Q)^(K−1)) times the absolute J coefficient and apply dominated convergence after division by Q(log Q)^(K−1). The K=1 case uses the count of integers instead of a logarithmic divisor asymptotic.

Now omit primes dividing D. Since a(q)<=tau_K(q), the resulting loss is bounded by

    O_K(Q(1+log Q)^(K−1) sum_(p|D) 1/p).

The [doubling-order bound](https://github.com/eliottcassidy2000/math/blob/8ee13e71f68aed5d2cf78c50dd4e42897061bfed/05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md) gives sum_(p|F_n)1/p = O(1/n), as in the one-row proof. For high enough n, depending only on the fixed shifts, this loss leaves a positive fraction. For the finitely many smaller n simply delete their finite exceptional prime sets in the Euler product and take the smallest positive constant. The large-sieve denominator is therefore uniformly >>_(t_i) Q (log Q)^(K−1). Taking Q comparable to sqrt H proves the weaker bound O_(t_i)(sqrt H/(log H)^(K−1)).

## 4. Two address conventions, and the Bott boundary

In the old signed division chart, using h as the **upper entry** means h=24k+sigma, sigma=±1, and the address is k=(h−sigma)/24, so (h−sigma)/6=4k. The + lane cannot survive: at p=3, h−1 is divisible by 3, where 2 is nonsquare. The − lane is not vetoed by that prime. If instead using h as the **common lower coordinate** for the two entries N_±=6h±1, the condition for those entries to have residues ±1 modulo 8 is h≡0 modulo 4. These two conventions are not interchangeable. In both, transport of a row keeps the finite-ring labels; it gives no periodicity statement about the usual Collatz map or integral consequences of real Bott stabilization.

The [archived marked Bott clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) distinguishes arithmetic frame from stable equivalence. Here the analogous distinction is observational: forgetting which translation produced a root edge would lose the ability to decide whether two tests are independent, merely meet, or are the very same test. The prime-order cycle argument records all of these incidences.

```js
let tests=0, shared=0,maxScaled=0;
const mod=(x,p)=>(x%p+p)%p,pr=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
for(const p of pr)for(const D of [1,2,3,4,5,7,17,32])if(D%p){
 const chi=new Int8Array(p).fill(-1);chi[0]=0;for(let x=1;x<p;x++)chi[x*x%p]=1;
 for(const T of [[0,1],[0,1,2],[0,2,4],[0,1,3,4],[0,2,4,6]])if(new Set(T.map(t=>t%p)).size===T.length){
  let count=0;
  for(let x=0;x<p;x++)if(T.every(t=>chi[mod(D-(x+t)**2,p)]>=0))count++;
  let scaled=Math.abs(count-p/2**T.length)/Math.sqrt(p);maxScaled=Math.max(maxScaled,scaled);
  if(scaled>2*T.length+2)throw [p,D,T,count];
  if(T.some((t,i)=>T.slice(i+1).some(u=>mod((u-t)**2-4*D,p)===0)))shared++;
  tests++;
 }
}
console.log({tests,shared,maxScaled});
```
