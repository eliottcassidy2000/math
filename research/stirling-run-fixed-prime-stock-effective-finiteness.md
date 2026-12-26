# Effective finiteness of fixed-prime stock in transitive run families

**PROVED** for a fixed finite positive-base exponential polynomial, using Matveev's linear-forms theorem. This extends the archived [Session282 run compiler](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md) beyond comparison against fixed signed exponential or polynomial corrections. It does not solve the existence of arbitrary Hamilton counts.

Let P(t)=∑_{j=1}^a c_j j^t, t≥1, c_j∈Z, c_a=A>0 and a≥1. For a finite set S of primes call a positive integer S-smooth if every prime divisor lies in S (including 1).

**Theorem.** P(t) is S-smooth for infinitely many t≥1 iff P(t)=A a^t identically for positive t and both A and a are S-smooth. In that case every positive t works. Otherwise the working t have an effective finite bound depending on the known coefficients and S.

Proof. If a=1 this is immediate. For a≥2 let C=∑_{j<a}|c_j|/A, η=(a−1)/a<1. Thus
```
P(t)/(A a^t)=1+O(Cη^t).
```
For sufficiently large t a putative S-smooth value is ∏_{p∈S}p^{e_p}; each e_p≥0 and e_p=O(t+1) since P(t)≤2A a^t. Define
```
Λ=∑_{p∈S}e_p log p − t log a − log A.
```
If Λ≠0, [Matveev's primary linear-form bound](https://doi.org/10.1070/IM2000v064n06ABEH000314), Theorems 2.1–2.2, gives |Λ|>(t+2)^(-K) for an effective constant K depending only on the fixed positive rational bases. Alternatively first expand A and a into their prime factors; the resulting logs of distinct primes are rationally independent by unique factorization, so Theorem 2.1 applies directly after omitting zero coefficients. In the same range, the estimate for P(t)/(A a^t) implies |Λ|≤2Cη^t. These contradict each other beyond an effective bound (the exponential decreases faster than the power). Therefore every sufficiently late hit has Λ=0, i.e. P(t)=A a^t. If a lower coefficient is nonzero, let j₀ be the largest such index; after division by j₀^t, the lower sum tends to the nonzero coefficient c_{j₀}. It cannot vanish beyond an effective bound. Thus infinitely many hits force all lower coefficients to vanish. If A or a has a prime divisor outside S then A a^t has one for every t≥1. Conversely the pure S-smooth monomial works at every positive t. This proves necessity, sufficiency, and effective finiteness. Empty S means P(t)=1, with the same proof or direct dominance. No estimate on the actual size of the enormous Matveev cutoff is asserted here.

## Run-basis version, including the zero-size boundary

Suppose a fixed module compiler yields
```
P(t)=∑_{r=0}^a A_r r! S(t,r),  A_r≥0 integers, A_a>0,
```
where S(t,r) is the Stirling number of the second kind and t is positive clone size. Then all bases are positive integers after omitting the zero base, the leading coefficient is A_a. The theorem applies directly, also to ordered two-cover stock. Its exact criterion is
```
A_a and a are S-smooth;
A_r=A_a binom(a,r),  1≤r≤a.
```
The binomial expansion follows from the count of maps out of a t-set to an a-set grouped by image size, a^t=∑_r binom(a,r)r!S(t,r). The functions r!S(t,r), r=1,...,a, are linearly independent on positive t, e.g. their square evaluation matrix at t=1,...,a is triangular with nonzero diagonal. Hence the criterion is iff.

**Important boundary:** the coefficient A_0 is invisible for t≥1 because S(t,0)=0. Infinite smooth hits cannot by themselves force A_0=A_a or P(0)=A_a. In the bare coefficient model A=(3,2,1) has P(0)=3 but P(t)=2^t at every t≥1. This is an algebraic hostile example, not asserted to be a realizable tournament core. To exclude a physical core using its zero-clone count one must additionally prove that its A_0 is tied to A_a. For dyadic stock take S={2}; nondyadic largest base is now excluded for infinitely many hits, and dyadic largest base is governed by the positive-run binomial vector. Smoothing by any finite prime alphabet has exactly the same obstruction.

## Archive transfer and checks

- [Session282](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md) supplies the positive-size Stirling formula and explicitly separates the empty boundary of the mixed tape; the zero-mode distinction is essential here.
- [Acyclic run tensor](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/cycle_opening_six_return_20261112/counts/PROOF.md) retains named endpoints and upper run counts before projecting to an exponential polynomial. Thus along affine synchronously growing acyclic variable-module schedules, once equal positive integer bases are grouped, the same theorem applies.
- [March S67h finite spectra](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) uses the discrete leading phase to separate growth rates. Here the additional nonzero logarithmic gap quantitatively separates an integer-valued stock from its leading mode even when the target lattice is multiplicative.

The finiteness result is a fixed-template obstruction. A changing core, cyclic variable-module quotient without a bounded-run formula, or an expanding set of allowed primes is not covered.
