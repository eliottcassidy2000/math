# An all-scale maximal bound for partially randomized Erdős #25 sieves

**Proved: almost-sure natural density under a guarded row-entropy condition.** This works with arbitrary fixed targets on the frozen primes, not only a rational palette. It is an all-scale sufficient result complementing the [mean logarithmic theorem for rational palettes](erdos25_random_prime_slice_rational_palettes_erdos_20261211.md). It does not prove the unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Partition the primes into F and R. For each distinct modulus m write m=ab with prime factors of a in F and of b in R. Prescribe a residue mod a and a residue mod b, and translate the latter by one common Haar variable z on G_R, the product of the p-adic integers for p in R. The rule is active only at n>=m. Let beta be the full Haar measure of the killed union in G_F × G_R, without the activation cutoff; translating by z leaves this measure unchanged.

Group the rules into rows g=(a,c), one for each frozen cylinder n=c mod a. Let U_g in G_R be the union of all R cylinders of the row before translation. A guard for g is any rule with modulus strictly smaller than the **least modulus in g** whose F cylinder contains the F cylinder of g. Let W_g be the union of the guards' R cylinders and let V_g=U_g minus W_g. These are measurable, and neither the guards nor the rows are required to be disjoint. Let v_g be the Haar measure of V_g and interpret v(1+log(1/v)) as zero at v=0.

**Criterion.** If
```
 sum_g [v_g (1+log(1/v_g))]/a_g < infinity,
```
then for Haar-almost every z the activated killed set has natural density beta. In particular its surviving set has logarithmic density 1−beta. The unguarded version with v_g replaced by Haar(U_g) also suffices. No independence between rows or times is needed.

## 1. Charges that are valid at the actual activation height

Choose each killed n's least active killing modulus. If its row is g then n>=m>=a_g, n=c_g mod a_g, and n−z belongs to V_g. Indeed, if n−z lay in a guard's R cylinder, that guard's F cylinder would also contain n and its smaller modulus would already be active. This is why guard ownership must include the modulus bound, not just formal cylinder containment.

Write rho_g in {1,...,a_g} for c_g. Define the one-sided maximal average
```
 M_g(z) = sup_{J>=1} (1/J) sum_{j=0}^{J-1} 1_{V_g}(rho_g+j a_g−z).
```
For X<a_g the row has no first hits up to X. Otherwise the number of available progression positions up to X is at most X/a_g+1<=2X/a_g. Its normalized first-hit count is therefore at most 2 M_g(z)/a_g, simultaneously for every X. The argument would fail for unactivated rows that could have their first integer before a_g.

Haar rotation by a_g is measure preserving. The weak (1,1) maximal ergodic inequality (apply the maximal ergodic theorem to 1_{V_g}−t) gives Pr(M_g>t)<=min(1,v_g/t). Integrate over 0<t<1 to get
```
 E M_g <= v_g (1+log(1/v_g)).
```
Thus the series of row maxima weighted by 2/a_g is finite almost surely. More precisely, the expectation of the supremum over **all** X of the normalized first-hit tail outside any finite row bank is bounded by twice the corresponding displayed entropy tail.

## 2. Finite row banks approximate the actual survivor density

For any fixed row, rotation by a_g on G_R is ergodic: every finite R quotient sees a unit step and hence a full cycle. By [Birkhoff's theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076138/), for each rule cutoff M the set U_g minus U_{g,<=M} has orbit frequency equal to its Haar measure almost surely, where U_{g,<=M} is the R union over rules in g of modulus at most M. There are only countably many rows and cutoffs, so use one full-measure set for all of them. On the given row progression the resulting density cost among all integers is at most Haar(U_g minus U_{g,<=M})/a_g, which tends to zero. Rules with m<=M are all active after M.

A finite union of rows consequently has the natural density of its Haar footprint: first approximate by a finite rule prefix using the preceding upper error bound, then use periodicity of the prefix and continuity from below. This remains true for arbitrary overlaps between these rows, since the errors are combined by the union bound, not by adding their densities. Exhaust the row set by finite banks. Their Haar footprints increase to beta, while the first-hit tail outside the finite banks tends to zero uniformly in X for almost every z by §1. This proves the criterion.

The full-Haar almost-sure result for global translations also follows in the degenerate case F empty; it was already proved by the [translation dynamics approach](https://erdosproblems.ai/wiki/research/erdos_25/translation_dynamics). Here the random law need not see the frozen coordinates at all, and there is no invariance assumption on their targets.

## 3. Divergent reciprocal mass with no redundant rule

Split primes so both F and R have divergent reciprocal sums. Take distinct primes a_j in F with divergent reciprocal sum as the frozen rows, all with residue zero. In R choose disjoint finite prime pools P_j, with total reciprocal mass between L_j and L_j+1 and minimum prime >10 L_j, where the integers L_j can be arbitrarily large. On row a_j use every b formed from exactly 2 L_j distinct pool primes, with target zero. The moduli are squarefree and primitive, and there are no guards across these rows. The R footprint is the probability of at least 2 L_j hits, a sum of independent Bernoulli variables with mean <=L_j+1. Testing with 2 to the power of that sum gives v_j <= exp(1−(2 log 2−1)L_j). The reciprocal mass of the products b, on the other hand, is at least a fixed positive fraction of L_j^(2L_j)/(2L_j)!: in the independent sampling with probabilities proportional to reciprocal prime size, the union bound for repeated draws loses at most (2L_j choose 2)/(10 L_j²). This lower bound grows exponentially in L_j by Stirling. Choose each L_j so that the row contributes at least 1 to the raw reciprocal sum of moduli, while its projected footprint is <=2^(−j−2). The row entropy sum converges, but the modulus reciprocal sum diverges.

Every modulus has positive private Haar measure. One can pick exactly its specified 2 L_j prime coordinates on its own pool and miss all other pools' threshold events, which has positive independent product probability. Thus this is not reciprocal divergence manufactured by adding redundant moduli. The criterion likewise allows the sum of projected widths to diverge: for single R primes b_j with divergent reciprocal sum matched to distinct F primes a_j in increasing order, v_j=1/b_j and the row entropy sum converges by a_j,b_j>=j and elementary comparison. Neither example is used to claim a deterministic theorem for every phase.

The unresolved part is an all-scale tail estimate without this entropy summability. Summing row maxima may overpay when bad excursions for different rows cannot coexist under the common phase, or when an earlier guard activates at an intermediate height rather than at the very start of a row.
