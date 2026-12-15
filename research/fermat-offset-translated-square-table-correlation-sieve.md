# Several actual offsets beat one offset: translated full-square tables and a cycle obstruction

Extend the [full-square O(sqrt H) sieve](https://github.com/eliottcassidy2000/math/blob/8029a6736d7184ce02c7f95d030463c9b96f5a33/research/fermat-offset-full-square-table-large-sieve.md). Fix any s distinct integer shifts t_1,...,t_s, with s>=1. Let D=F_n=M²+1 as in the Fermat orientation problem. The number of integers h in **any** interval of length H>=2 for which **every** D−(h+t_i−M)² is an integer square is

    O_(t_1,...,t_s)( sqrt(H)/(log H)^(2^s−2) ),

uniformly over all n>=2 and all interval origins. In particular requiring two different translated offsets costs two extra powers of log H. This is about simultaneous distinct offsets on one Fermat rung, not about forcing a second orientation or counting an arbitrary Collatz trajectory.

## 1. The root graph supplies the missing independence test

Work at an odd prime p>s with p not dividing D or any nonzero t_i−t_j. Choose a square root sqrt(D) in the algebraic closure. Regard each quadratic as an unordered edge on its two roots M−t_i±sqrt(D). All edges have the same marked difference 2sqrt(D), up to orientation. In the additive group of characteristic p, any nonzero difference has order p; hence the full graph of this step is a union of cycles of length p. Our edges are distinct and, there being fewer than p, they form a forest. **Shared roots are allowed**: a path of two or more edges is not itself a collision of the entire square test. Any nonempty subfamily has a vertex of odd degree. Thus the corresponding product of quadratics is not a square up to a constant.

By the [quadratic Weil bound](https://assets.press.princeton.edu/chapters/i9766.pdf#page=2), reducing modulo squares if some roots are repeated, each nonempty character product has complete sum O_s(sqrt p). Expand the product of the s indicators (1+chi(f_i))/2 and correct the at most 2s rows with a zero. The joint row count is

    nu_s(p) = p/2^s + O_s(sqrt p).

This argument is a literal degree-two finite-cycle test from the marked multiplication-table roots, not an independence heuristic. It also explains why feeding both signed /6 labels of the **same** h gives no extra logarithm: they relabel the same edge. The reflected wing 2M−h likewise gives the very same square. A different, fixed translation h+t gives a distinct edge. The forest proof is deliberately not a claim that arbitrary affine Collatz words of distinct slopes give forests.

## 2. The arithmetic large sieve turns s square rows into a log exponent

Let K=2^s−1. For all sufficiently large good p, the [Montgomery large-sieve weight](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) is

    (p−nu_s(p))/nu_s(p) >= K − C_s/sqrt p > 0.

If any p has no admissible row the target set is empty, and the theorem is automatic. Otherwise, initially ignore only the fixed small primes and primes dividing a difference of shifts. Put a(p)=K−C_s/sqrt p on the remaining primes and zero on those fixed exceptional primes; extend multiplicatively on squarefree numbers and set a(p^j)=0 for j>=2. Its Dirichlet series is zeta(s)^K J(s); the Euler factors defining J converge absolutely for Re(s)>1/2, since the linear error is O(p^(−1/2)) and the higher terms are O(p^(−2 Re(s))). In particular J(1)>0. Convolving with the usual K-fold divisor function gives

    sum_(q<=Q) a(q) ~ [J(1)/(K−1)!] Q (log Q)^(K−1).

For completeness the elementary leading term of the divisor sum and absolute convergence of J at 1 suffice: dominate each convolution term by O_K((Q/d)(1+log Q)^(K−1)) times the absolute J coefficient and apply dominated convergence after division by Q(log Q)^(K−1). The K=1 case uses the count of integers instead of a logarithmic divisor asymptotic.

Now omit primes dividing D. Since a(q)<=tau_K(q), the resulting loss is bounded by

    O_K(Q(1+log Q)^(K−1) sum_(p|D) 1/p).

The [doubling-order bound](https://github.com/eliottcassidy2000/math/blob/8ee13e71f68aed5d2cf78c50dd4e42897061bfed/05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md) gives sum_(p|F_n)1/p = O(1/n), as in the one-row proof. For high enough n, depending only on the fixed shifts, this loss leaves a positive fraction. For the finitely many smaller n simply delete their finite exceptional prime sets in the Euler product and take the smallest positive constant. The large-sieve denominator is therefore uniformly >>_(t_i) Q (log Q)^(K−1). Taking Q comparable to sqrt H proves the stated log exponent K−1.

## 3. Two address conventions, and the Bott boundary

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
