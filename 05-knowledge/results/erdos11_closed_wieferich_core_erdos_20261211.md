# Erdős #11: a sharper exceptional-density bound and a closed-core Haar argument

**Proved:** an exact finite reduction for every exponent covering bank, and a positive Haar gap when the unlifted prime set is finite and its closed core fails to cover. **New quantitative bound:** the exceptional density relative to the odd integers is below 10^(-2345) using the stated finite inputs. We also give a short conditional-expectation proof of the known finite-cover density identity. This does not prove [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11), which asks about every odd integer.

[Granville and Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf#page=5) reduce a progression of counterexamples to a covering system on the exponent. For each odd prime p, put t_p=ord_p(2) and T_p=ord_(p²)(2). A fixed residue n modulo p² either does not screen any exponent, or screens one class modulo T_p. Call p **unlifted** if T_p=t_p (the base-two Wieferich condition), and **lifting** otherwise. A lifting prime has T_p=p t_p; the other prime factors of its screen period are strictly smaller than p, because t_p divides p−1.

[Shannon's concurrent analysis](shannon_erdos11_wieferich_cover_core_20261211.md) independently gives the same finite reduction and the sharp six-row coverage 13348/49140. The [concurrent cyclotomic-capacity and CRT bound](erdos11_wieferich_cyclotomic_capacity_230_20261211.md) gives a stronger numerical obstacle: at least 230 additional Wieferich primes in any finite cover. The exact core pruning also appears in [the November density note](erdos11_exact_density_square_phase_refinement_20261129/README.md). The distinct additions here are the deterministic positive-measure extension from a noncovering core and the sharper density bound, not another finite-row count.

## Exact finite quotient

Start with the unlifted primes W present in a given finite bank. Mark every prime divisor of their periods T_w. If a marked prime p is a lifting prime of the bank, mark every prime divisor of T_p as well. Repeat to closure S. The rule at p itself is added to the **core** exactly when p is lifting and p lies in S; retain all the unlifted rules W whether or not their prime indices are marked. One can ignore rules with no selected exponent class if desired. This closure only adds finitely many primes: outside W each added smaller factor is strictly below its lifting parent.

Then the original bank is a complete cover **if and only if** its core is a complete cover. One implication is inclusion. For the other, freeze a CRT residue avoiding the core, if there is one. Restore the omitted exponent coordinates at primes in increasing order. When the lifting prime p outside S is reached, all smaller coordinates in t_p are already known. The p-rule either does nothing or excludes just one p-residue. Avoid it without changing any earlier result. The same argument applies when some smaller coordinate has no associated rule and only needs to be assigned an arbitrary value. All core rules depend only on the marked coordinates, so no restoration spoils the chosen core residue.

This extends [Weil's Fermat-factor case](weil_erdos11_fermat_factor_square_cover_20261211.md): if the roots of the closure are only dyadic, all odd lifting primes are outside it. Here an arbitrary unlifted period can really freeze odd prime coordinates as well.

**Example.** If W is contained in {1093,3511}, the maximal core uses the unlifted periods 364,1755 and lifting rules at 3,5,7,13 with periods 6,20,21,156. The marked set is {2,3,5,7,13}, and the core lcm is 49140. For every assignment the uncovered core fraction is at least
```
 1−1/364−1/1755−1/6−1/20−1/21−1/156 > 0.725.
```
Thus an arbitrary number of other lifting primes cannot complete a cover in this bank. No claim about the existence of further unlifted primes is needed.

## Positive Haar gap with a finite set of unlifted rules

Now allow *all* lifting primes and a specified finite set W of unlifted primes, using arbitrary classes or blanks. Form the same finite core, now with every lifting rule available for closure, and let rho be the core's uncovered Haar fraction in the profinite exponent space. If rho=0 the finite core already covers. If rho>0, the full exponent space has a survivor set of positive Haar measure, uniformly over every assignment to the lifting primes outside the core.

Indeed, stop the restoration at a prime threshold P above the core. Conditional on every previous choice, an outside lifting prime p excludes at most 1/p of its own coordinate. By successive CRT integration the surviving mass through P is at least rho times the product of (1−1/p) over all odd primes p<=P, hence at least c rho/log P by Mertens' theorem. For the remaining rules the unconditional total width is
```
 sum_(p>P, lifting) 1/(p t_p) = O(1/(sqrt(P) log P)).
```
For an elementary verification, split the primes in [Y,2Y) at t_p=sqrt(Y). For each exact t<=sqrt(Y), their product divides 2^t−1, so their number is O(t/log Y). Weighting by 1/(Yt) and summing gives O(1/(sqrt(Y) log Y)). For t>sqrt(Y), use the elementary prime-count upper bound O(Y/log Y) on that interval, which gives the same estimate. Sum over dyadic Y>=P. For sufficiently large P depending on rho, the unconditional tail is strictly less than half the surviving mass through P. This also gives a positive uniform gap depending only on W when its core does not cover: one can lower bound rho by the reciprocal of the lcm of the core periods.

The finite cover reduction alone would **not** imply this positive gap. It is important that the lifting tail is smaller than the quantitative cost of restoring the coordinates up to P.

## An infinite unlifted bank with only finitely many order primes

The same Haar statement holds when W is infinite but the union of the prime supports of all T_w is finite. Close that finite set S under the lifting periods as before. All the W rules and the finitely many lifting core rules are then measurable in the product of the p-adic coordinates for p in S, even if their periods have unbounded powers. Let rho be the Haar measure of the complement of the core there. If rho>0, conditioning on this measurable event leaves every outside prime coordinate Haar until it is assigned; the prefix product and tail proof work unchanged and give a positive gap depending on rho alone. If rho=0, the full bank also covers almost every profinite exponent. Thus this model reduces an infinite lifted bank to the core **without** requiring a finite critical period; zero core Haar measure need not mean a finite literal cover.

## A conditional-expectation proof of the known exact density identity

The [uniform covering gap of Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf#page=6) is a sufficient condition for almost-all representability. [Sun and Zhao, Theorem 6.2](https://arxiv.org/html/2609.13894v1#S6) proved the unconditional almost-all/finite-cover equivalence. The [November refinement](erdos11_exact_density_square_phase_refinement_20261129/README.md) already identifies the exact density with the zero atom and the finite-cover probability, using one surviving finite coset. The proof below averages over the whole conditional surviving set instead.

Let omega be the random collection of independent uniform residues n mod p² at all odd primes. For a cutoff P let Z_P(omega) be the Haar measure in the profinite exponent space of the set of exponents not covered by the selected prime-square rules at p<=P. Let Z=lim Z_P. Conditional on the residues through P, and for **each fixed profinite exponent**, the probability that a later p kills it is exactly 1/p²: n must have the single residue 2^e mod p², defined from e mod T_p. The later primes are independent; no independence across exponents is used. By Fubini,
```
 E[Z | residues through P] = Z_P · product_(p>P)(1−1/p²).
```
On Z_P>0, the conditional expected *fraction of that surviving set lost later* is consequently 1−product_(p>P)(1−1/p²). If Z=0 this fraction is exactly one. Conditional Markov's inequality gives
```
 0 <= Pr(Z=0) − Pr(Z_P=0) <= 1−product_(p>P)(1−1/p²) <= sum_(p>P)1/p².
```
Since Z_P=0 is equivalent to literal total coverage by a finite periodic bank, the zero atom of Z is precisely the probability that some finite prefix covers. This works even if infinitely many critical primes are active, and even on phases at which the deterministic uncovered fractions of finite prefixes shrink extremely quickly. The division by the *conditional surviving mass* is the key.

For the transfer to actual odd integers, use the [limiting representation-law argument](conjectures_io_squarefree_density_exponent_sheets_20261129/README.md). For n uniform among the odd integers in (X,2X], exponents 1 through floor(log_2(X/2)) omit only O(1) candidate exponents. At a fixed prime cutoff P, the restriction on exponents is periodic, and the n-residues become uniform by CRT. Above P, the expected fraction of candidate exponents lost is at most sum_(p>P)1/p²+O(X^(-1/2)), uniformly in the exponents used: each positive n−2^e<=2X sees only p<=sqrt(2X), and each congruence contributes at most one discrepancy in the interval count. Truncation and then bounded Lipschitz testing therefore give convergence in distribution of the normalized representation count to Z. Summing dyadic intervals gives the same convergence on [1,X].

The limsup of the fraction of actual exceptions is at most Pr(Z=0), by the closed singleton test in this distributional limit. On the other hand, for any fixed P, the residue patterns having Z_P=0 are periodic positive-integer congruence constraints of density Pr(Z_P=0) relative to the odd integers. Every n satisfying such a pattern is an exception: every exponent is covered, including exponent zero if it is allowed. Hence the actual liminf is at least Pr(Z_P=0) for each P. Let P increase. Both limits agree, and the same O(sum_(p>P)1/p²) inequality bounds the error of approximating this density by finite covering patterns.

In particular, **there are positive-density exceptions if and only if some finite exponent covering bank exists**. The forward implication follows from the zero-atom identity, and for the reverse implication CRT realizes any finite bank of exponent classes by assigning n=2^e mod p² at its primes. Combining with the closed-core reduction, positive density occurs if and only if one such finite *closed* core covers. This identifies the almost-all question unconditionally; it does not decide the finite covering question or rule out isolated counterexamples. The positivity results for finite critical cores above are additional deterministic statements about individual residue phases, not prerequisites for this density theorem.

## Quantitative consequence: upper density below 10^(-2345)

This upper density is relative to odd integers. It uses two published or reproducible finite inputs: the [Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) excluding additional Wieferich primes below B=6.7·10^15, and [Shannon's exact ordinary-prime subtotal](shannon_erdos11_wieferich_cover_core_20261211.md) below 2^20. It does not assume finiteness or summability of the unlifted primes. The method adds cyclotomic order capacities (also used in [the concurrent finite-cover work](erdos11_wieferich_cyclotomic_capacity_230_20261211.md)) to the earlier distinct-prime moment argument; a count of the minimum number of rows in an exact cover by itself does not control the Haar zero event.

### Baseline and available weights

Shannon's core maximum 13348/49140 and the ordinary-prime subtotal 46637867960/10^12 account for the two known Wieferich primes and all lifting primes below 2^20. The remaining lifting tail is <0.0007. To see this explicitly, in the dyadic band (2^k,2^(k+1)] split by t_p<=U=2^floor(k/2). For each such exact t the product of these primes divides 2^t−1, so their number is at most t/k and their total lifting weight at most 1/(k·2^k). For t>U use the binomial-coefficient bound of 2^(k+1)/k primes in the band. The total from the band is at most U/(k·2^k)+2/(kU)<=4/(k·2^(k/2)). The sum starting at k=20 is less than 0.0007. Hence the baseline screens at most **0.319** of the Haar exponent space, uniformly over assignments.

For each unknown Wieferich prime p, write Y_p=A_p/T_p, where A_p says that the random n residue activates this prime. Then E Y_p=1/p², independently across p. If Z=0, the additional weight S=sum Y_p is at least h=0.681. However the largest possible summands cannot all have the smallest possible order. For a given t, all those distinct primes of order t have their squares dividing the same cyclotomic value Phi_t(2): they divide 2^t−1 to exponent at least two and divide no 2^d−1 for proper divisors d of t. By Möbius inversion in 2^t−1,
```
 log_2 Phi_t(2) < phi(t)+2.
```
Indeed the absolute error is bounded by the sum of −log_2(1−2^(−d)) over all d>=1, which is strictly less than 2 (bound the d>=2 part by (4/3)sum 2^(−d) in natural logarithms). Since every unknown p is at least B and B²>2^105, order t supplies at most floor((phi(t)+1)/105) slots. This is a generous count; no actual prime factorization of cyclotomic values is assumed.

### Distinct-prime moment with a shrinking budget

Form the multiset of permitted order slots and sort by increasing t. Let s_j be the sum of the first j reciprocal orders (s_0=0). On S>=h, after selecting any j distinct primes, the remaining weight is at least h−s_j. Therefore the order-r distinct product sum is at least the product of h−s_j for j=0,...,r−1, as long as these factors are positive. Its expectation is at most B^(−r), since the variables are independent and sum_(p>B)1/p² <=1/B. Finite prefix computations extend to infinite primes by nonnegative sums; the estimate remains valid even if S can be infinite on an exceptional null set.

Take r=155. The largest selected slot order is 319, and s_154<0.679289, so all factors are positive. The ratio
```
 B^(-155) / product_(0<=j<155) (h−s_j)
```
is strictly less than 10^(-2345). The following replay rounds each reciprocal upward to a multiple of 10^(-12), making every denominator factor a certified lower bound. The limiting distribution in the preceding section transfers this bound on Pr(Z=0) to the upper density of exact failures: use a closed threshold decreasing to zero, not convergence of the mass at zero.

```javascript
const Y=320, phi=Array.from({length:Y},(_,i)=>i);
for(let p=2;p<Y;++p) if(phi[p]===p)
  for(let j=p;j<Y;j+=p) phi[j]-=phi[j]/p;
const slots=[];
for(let t=2;t<Y;++t) for(let j=0;j<Math.floor((phi[t]+1)/105);++j)
  slots.push(t);
const M=10n**12n,ck=x=>{if(!x)throw Error("certificate failed");};
ck(6700000000000000n**2n>2n**105n);
ck(slots.length>=155 && slots[154]===319);
const v=slots.slice(0,154).reduce((a,t)=>a+(M+BigInt(t)-1n)/BigInt(t),0n);
ck(v < 681000000000n);
// The ordinary-prime tail is bounded by (4/20)·2^-10 / (1−1/sqrt(2)).
ck(7072n**2n > 50000000n); // 1/sqrt(2) < 7072/10000
ck(5n*1024n*2928n*7n > 10000n**2n);
ck(13348n*M + 49140n*(46637867960n+700000000n)
   < 49140n*319000000000n);
const B=6700000000000000n, H=681000000000n;
let partial=0n,den=1n;
for(let i=0;i<155;i++){
  ck(partial<H); den*=H-partial;
  const t=BigInt(slots[i]); partial+=(M+t-1n)/t;
}
ck(M**155n*10n**2345n < B**155n*den);
```

The result is a very small positive bound, not zero, and not a bound on the number or first location of any possible exception.
