# Coherent Erdős #25 for summable perturbations of rational centers

Let D be any set of distinct positive moduli, with one coherent center alpha in the profinite integers. At modulus q use alpha mod q, activated at n>=q. Write alpha_p for the p-adic coordinate. Suppose there is a rational a/b with b>0 such that
```
 sum_(p not dividing b) p^(-1−v_p(alpha_p−a/b)) < infinity,
```
where an exactly equal coordinate contributes zero. Coordinates at primes dividing b are arbitrary. Then the activated union has logarithmic density equal to its unactivated Haar mass. This puts **no moment or rank condition on the generating moduli or their first cells**. For example, the theorem allows all prime coordinates to differ from a fixed integer starting at the second digit, since sum p^(-2) converges. First-digit disagreements are also allowed on a reciprocal-summable set of primes.

The result uses [Davenport–Erdős's multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) and is complementary to [the coherent first-cell moment condition](https://github.com/eliottcassidy2000/math/blob/b699328077ae796b83063b7e69b843a4a3b19bc2/05-knowledge/results/erdos25_coherent_log_quotient_cell_moment_erdos_20261210.md). It is not the general coherent case and makes no claim of natural density for arbitrary D.

## 1. Multiples in an arithmetic progression

If a set of generators is entirely coprime to A, the full set U of their multiples has the same conditional logarithmic density in **every** residue class mod A, including nonunits. For any finite prefix this is CRT and periodicity. Taking larger prefixes shows the lower logarithmic mass in each class is at least mu(U)/A. The sum over the finitely many classes is exactly mu(U) in the limit by Davenport–Erdős, so each lower bound must also be its upper bound. This argument needs neither a Tauberian theorem for characters nor independence across the generators.

If the generators are primitive under divisibility, their *own* logarithmic density is zero: after any fixed finite prefix, each remaining generator lies in the full multiples set but outside the multiples of that prefix. The logarithmic size of this difference tends to zero with the prefix. Consequently the union of finitely many fixed dilates of the primitive generator list also has log density zero.

## 2. Process all exceptional-prime digits in finite charts

First suppose alpha equals a/b at every prime outside a finite S, which includes the primes of b. Let Q=prod_(p in S) p^K, and discard the charts where n agrees with alpha modulo p^K for any p in S. Their total normalized density (integer or Haar) is at most sum_(p in S) p^(-K). On any other residue chart n=c mod Q, the values of v_p(n−alpha_p) for p in S are all <K and are fixed by the chart.

Write each generator q=e d with e supported in S and d coprime to Q. The eligible e for a chart are exactly the ones allowed by its fixed digits, and all of them divide Q. For the remaining part the relaxed hit condition is just **d divides bn−a**. Thus, with activation temporarily ignored, there is one ordinary set of multiples of chart-eligible d on the progression bn−a≡bc−a mod bQ. By section 1 its conditional log density is the Haar mass of those multiples. In converting weights, 1/n=b/(bn−a+a); replacing this by b/(bn−a) costs only a summable error after omitting a finite initial range. On the Haar chart the affine map bn−a preserves uniform distributions at all primes outside S, because b is a unit at each of them. Therefore this conditional density is exactly the unactivated Haar mass on that chart.

Activation must still be paid. Replace the chart's outside list by its primitive core. Whenever a relaxed hit is not activated, take a matching primitive generator d and any one eligible e attached to it. Then e d>n while e<=Q, so (bn−a)/d is a positive integer bounded by bQ+|a| for all sufficiently large n. Thus the missed hits map into a fixed finite union of dilates of the primitive generator list, which is logarithmically null by section 1. Passing along an arithmetic progression and the affine height change cannot increase a logarithmically null set to positive log density. Summing the good charts and then letting K tend to infinity proves the finite-exception result. For fixed S and D the argument is uniform in the exceptional coordinates: for any fixed K there are only finitely many possible charts and eligible subfamilies, and the discarded share is uniformly bounded.

## 3. Pass to summable digit perturbations

For finite S containing the denominator primes, replace alpha_p by a/b outside S. Denote the new coherent center by alpha^S. A generator whose residue changes must contain p^t for some outside prime, where t=1+v_p(alpha_p−a/b). On integers a changed hit in either system has n>=q>=p^t. Thus it is covered by the activated single cylinder of modulus p^t at either the old or the new center. In [1,X] each such cylinder contributes at most floor(X/p^t). The two activated unions consequently differ in at most
```
 2X sum_(p outside S) p^(-1−v_p(alpha_p−a/b))
```
points, for every X. Haar symmetric difference has the same bound without X by the union bound. Partial summation turns the uniform count bound into the same upper logarithmic bound. The finite-exception centers have exact log density by section 2, so letting S increase and using the assumed summability proves the theorem. The convergence is uniform over any family whose discrepancy tails are uniformly summable, with fixed a/b and modulus family.

This measures the cost of the first *changed coordinate* rather than the number of generators using it. A single such coordinate may occur in infinitely many moduli with divergent reciprocal sum.
