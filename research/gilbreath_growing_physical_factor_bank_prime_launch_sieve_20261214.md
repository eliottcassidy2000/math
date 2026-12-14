# A factor bank can miss a polynomial physical window at genuine prime launches

**Proved unconditionally for a fixed admissible address mask.** The [fixed-physical-radius density](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) extends to a growing wheel and an actual next-prime gap of logarithmic size. The narrowing step is to sieve the unwanted successor contenders *within* the rough-address family, not to discard them using an unconditioned prime-pair estimate.

Fix distinct positive integers A and write m=|A|. Assume {0}∪2A is admissible. Let X<P≤2X be a prime launch, let B≥max A be an integer, and require the successor of P to exceed P+2B. For each a in A require that P+2a have no prime divisor ≤H. Define
```
ν_l = #{−2a mod l : a∈A, −2a≠0 mod l},
D_A(H) = ∏_(l≤H) (1−ν_l/(l−1)),
L_X = li(2X)−li(X).
```

* If H=X^{o(1)} and B=o(log X), the number of such launches is (1+o(1)) L_X D_A(H).
* There are constants η,c>0 depending only on A such that for H=X^η and B=floor(c log X), there are ≫_A X/(log X)^(m+1) such launches in every sufficiently large dyadic interval. All named labels are composite, and none shares a nontrivial factor with any other odd label within physical distance 2H. Any fixed divisor cache is eventually inside the excluded wheel.

The polynomial-power statement is a lower bound of the expected order, not an asymptotic at a fixed positive power. It concerns fixed offsets, not offsets selected by the old prime fold or observations across a fixed number of prime launches.

[Ramanujan's parallel CRT construction](https://github.com/eliottcassidy2000/math/blob/5c175f1b3c675a9bfb97a01867b3695f5d99bdfc/research/ramanujan_gilbreath_logarithmic_physical_factor_bank_and_prime_gap.md) gets logarithmic roughness and a logarithmic gap infinitely often. [Shannon's concurrent subpower sieve](https://github.com/eliottcassidy2000/math/blob/884765c93a3130c971ad53dca2318c2e494244b7/research/gilbreath_adaptive_fixed_wheel_factor_bank_subpower_radius_20261214.md) permits selection by an initial fixed phase and also handles two-sided blank tapes. Here the additional scale is a fixed positive power for H and a fixed positive multiple of log X for the blank half-corridor, with a quantitative lower count. Both claims above also hold with a blank corridor on **both** sides of P: include −B≤j<0 in the same upper bound (use absolute values in the divisor products). The sum costs a constant factor, absorbed by choosing c smaller in the power-scale case.

## Prime launches before imposing consecutiveness

Start with the primes in (X,2X]. For squarefree d supported on primes ≤H, the simultaneous forbidden condition at each prime factor of d is the union of ν(d)=∏ν_l reduced classes modulo d. Its predicted mass is L_X·ν(d)/φ(d). On d≤X^(1/3), the weighted aggregate remainder is negligible to every fixed log power. Indeed [Bombieri's level-of-distribution theorem](https://doi.org/10.1112/S0025579300005313) bounds Σ_d E_d by X/log^K X for arbitrary K, where E_d is the largest reduced-class discrepancy in the interval. The trivial count bounds E_d≪ (X/d)·2^ω(d). Thus Σ_d ν(d)^2 E_d ≪_A X(log X)^C for a fixed C, by the Euler product for Σ_(d≤D) (2m²)^ω(d)/d. Cauchy–Schwarz then gives Σν(d)E_d ≪_A X/log^J X for any fixed J upon choosing K large.

Admissibility gives ν_l/(l−1)<1. This density has fixed sieve dimension at most m, since ν_l≤m and the finitely many small primes have fixed factors. Use the fundamental lemma ([Ford, Theorem 3.6, p. 38 of the PDF](https://ford126.web.illinois.edu/sieve2023.pdf#page=38)) at level X^(1/3). For H=X^{o(1)} this gives (1+o(1)) L_X D_A(H) rough launches before removing short successor gaps. At H=X^η it yields at least (1/2)L_X D_A(H) when η is chosen sufficiently small. When H stays bounded the same conclusion with 1+o(1) follows by the finite sieve or PNT in progressions. As H tends to infinity, D_A(H) ≍_A (log H)^(-m) by the fixed-mask Euler product and Mertens, as in the fixed-radius proof.

## Remove the whole short successor corridor with a mixed cutoff

Uniformly for 1≤j≤B≤log X, count rough launches for which P+2j is prime. Put z=X^δ where δ>0 is a small fixed constant depending only on m, with H≤z. Sieve **integers** in (X,2X] with the local forbidden forms x and x+2j at primes up to z, but include the forms x+2a, a∈A, only at primes up to H. This is a necessary screen for the event; all candidate primes exceed z. If some local forbidden set fills a prime, the event is empty. Otherwise the sieve has bounded dimension m+2 and uniform constant: for each prime the forbidden number is at most m+2, and the remaining densities at small primes are integer multiples of 1/l. At level X^(1/3), the remainder for squarefree d is at most (m+2)^ω(d) by CRT and interval counting. Its sum is ≪_m X^(1/3)(log X)^C. The upper half of the same fundamental lemma bounds the count by a constant times X times its local product, plus this negligible error.

If j∉A, away from a fixed finite set and primes dividing j∏_(a∈A)(j−a), all m+2 forms are distinct at primes ≤H and both prime forms are distinct above H. Use Mertens at the two cutoffs to bound the product by
```
C_A (log z)^(-2)(log H)^(-m) F(j),
F(j) = ∏_(l | j∏(j−a)) (1+C_m/l).
```
The average of F(j) for 1≤j≤B, j∉A, is bounded depending only on A. Indeed write F as bounded above by the product of m+1 shifted copies of f(n)=∏_(l|n)(1+C_m/l), with nonzero absolute arguments. By Hölder it suffices to sum f(n)^(m+1) up to B+max A. Expanding it in squarefree divisors has nonnegative coefficients h(d) with h(l)=O_m(1/l). The sum is at most (B+max A)Σ h(d)/d, and this Euler product converges. Because B≥max A, the mean bound is O_A(1).

If j∈A then a rough form coincides with the proposed second prime; the dimension below H drops by one. There are only m such indices and their local products are ≪_A (log z)^(-2)(log H)^(1−m). This duplicate-form term must not be treated as a generic j. Summing all removed launches by the union bound therefore costs
```
O_A( L_X D_A(H) · (B + log H)/log X ).
```
This is o of the main term in the first regime. In the second choose η≤δ small enough for the rough-launch lower bound and for the duplicate-form loss, then c small enough for the remaining loss. Positive mass remains. The successor condition makes the named labels composite, and if two distinct odd numbers at separation ≤2H share a prime factor then that odd prime divides their half-difference and is ≤H. This gives exactly the physical obstruction.

## Historical transfers and finite check

- [July q-adic prefix collision spectrum](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/01-canon/theorems/THM-2352-q-adic-prefix-residue-collision-spectrum.md) distinguishes a finite conditioning cylinder from a tail invariant. Here the proof enlarges the finite wheel by average distribution rather than assuming that a fixed-cylinder density persists at a moving cutoff.
- [November harmonic boundary and first-missing-speed chamber](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/session137_overnight_proof_frontiers_20261102/harmonic_owners/README.md) isolates the first missing mark before controlling a scalar floor. Here it is important to impose the *whole* candidate successor corridor and to separate named from unnamed contenders; no Lonely Runner bound is imported.
- [Pollock rough-cofactor bank](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/riemann_pollock_rough_cofactor_quarter_log_20261210.md) buys a growing roughness threshold by fundamental-lemma weights and averages its additional local correction. Here the correction is instead a shifted collision singular factor. Neither representation of tetrahedral sums nor prime-tuple distribution transfers.
- [Atlas wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) distinguish a phase palette from actual gaps. Here the launch and its next-prime inequality are actual, while the fold-selected hot addresses and required tail payments remain unproved.

The elementary replay below illustrates why the subtraction is not negligible at arbitrary small numerical X. For A={1,3}, X=10^6, H=97, there are 2,894 rough launches and 483 whose genuine successor is past P+6. Higher H at that finite scale can remove most of the rough count; this check is not a numerical estimate of η or c.

```js

const N=2000150,P=new Uint8Array(N);
for(let p=2;p*p<N;p++)if(!P[p])for(let q=p*p;q<N;q+=p)P[q]=1;
const primes=[];for(let p=2;p<N;p++)if(!P[p])primes.push(p);
const A=[1,3],rows=[];
for(const X of [100000,500000,1000000])for(const H of [13,31,97,317]){
 const wheel=primes.filter(p=>p<=H);let D=1;
 for(const p of wheel){let t=new Set(A.map(a=>((p-(2*a)%p)%p)).filter(Boolean));D*=1-t.size/(p-1);}
 let base=0,rough=0,hot=[0,0],all=[0,0];
 for(let i=0;i<primes.length-1;i++){
  const p=primes[i];if(p<=X||p>2*X)continue;
  base++;
  if(!A.every(a=>wheel.every(l=>(p+2*a)%l)))continue;
  rough++;
  for(let j=0;j<2;j++){const B=[3,6][j];if(primes[i+1]>p+2*B)hot[j]++;else all[j]++;}
 }
 rows.push({X,H,base,D,rough,far3:hot[0],far6:hot[1],removed3:all[0],removed6:all[1]});
}
console.log(JSON.stringify(rows));

```
