# One-sided Frobenius coloring knots for Dedekind RH

Inspired by the [identity-residue lower test](https://github.com/eliottcassidy2000/translations/blob/c162be2aa74e46e56f45ec5fe9f9b38f076c9735/dirichlet-grh/one-sided-identity-prime-knot.md) and the [degree-one Euler-row reduction](../05-knowledge/results/grh_split_prime_pascal_escape_20261209.md). This is an exact criterion, not a proof of the lower bound.

## The test

Let F have degree n≥2 over Q, let L be its normal closure, and let G act faithfully on the n embeddings Ω of F. At each p unramified in L, let c(p) be the number of distinct irreducible factors of a defining polynomial modulo p, omitting the finitely many additional bad primes, or equivalently the number of prime-ideal factors of p in F. This is the cycle count of Frobenius on Ω, irrespective of how long the cycles are.

Choose a palette of b≥2 colors for which some coloring of Ω has trivial stabilizer in G. In particular b=n always works. Let h be the number of G-orbits on b-colorings. Then RH for ζ_L is equivalent to the eventual single inequality at the good rational primes P:
```
Σ_(p≤P, good) b^c(p) log p  ≥  h P − C_(F,b) sqrt(P) log²(2P).
```
No split-prime selection and no Artin holomorphy are needed. When G=S_n, b=n is best possible for the trivial-stabilizer construction, and h=binom(b+n−1,n). When G=A_n, n≥3, the corresponding sharp palette is n−1: a single repeated pair is allowed, but a triple or two repeated pairs yield a nontrivial even permutation.

## Galois set transfer

For any nonempty finite G-set Y, decompose it into orbits G/H_i, one per occurrence, and form the product Z_Y(s)=∏_i ζ_(L^H_i)(s). If w_Y(g) is the fixed-point count, unramified degree-one primes in the intermediate fields give exactly w_Y(Frob_p). The logarithmic derivative of Z_Y differs from the series of these weighted rational primes by a function holomorphic for Re(s)>1/2: the omitted unramified rows have total prime exponent at least two and each of finitely many bad primes contributes a series holomorphic for Re(s)>0.

The pole of Z_Y at 1 has order h=|Y/G|. Set D(x)=Σ_(p≤x, good) w_Y(Frob_p) log p − hx. For Re(s)>1 its Mellin transform is [−Z'_Y/Z_Y − E(s)]/s − h/(s−1) with the holomorphic correction E just described. It has no pole at 1. At any off-line zero ρ of any constituent with Re ρ>1/2, the residue is −m/ρ with m the positive sum of multiplicities. In particular, a real pole in this region has negative residue. No cancellations can occur across fields.

The lower inequality need only be checked at primes with positive weight. For x large and P the next positive-weight prime strictly greater than x, subtract at most |Y| log P from the bound at P. The resulting lower comparison hP − C sqrt(P)log²(2P) − |Y|log P is eventually increasing, so the same bound holds at x with the extra log term absorbed. Such P always exists, since completely split primes have positive weight. Add a positive majorant of this lower error to D and truncate a finite initial interval. By Landau's lemma for a nonnegative Mellin integrand (see the [identity-residue proof and its reference](https://github.com/eliottcassidy2000/translations/blob/c162be2aa74e46e56f45ec5fe9f9b38f076c9735/dirichlet-grh/one-sided-identity-prime-knot.md)), a convergence abscissa larger than 1/2 must be a real singularity. A negative-residue pole there contradicts nonnegativity as s tends to the abscissa from the right. Therefore there are no poles in Re(s)>1/2. The functional equations give RH for every constituent. Conversely, constituent RH gives the bound by the fixed-field prime ideal explicit formula ([Lagarias–Odlyzko, §7](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf)), omitting prime exponents ≥2 at a cost O_Y(sqrt(x)log²(2x)).

If Y has a free orbit, L itself is a constituent. Conversely RH for ζ_L implies RH for every intermediate field by [Aramata–Brauer](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2438.pdf): L/L^H is Galois and ζ_L/ζ_(L^H) is entire. Thus the positive product test is equivalent to RH for L whenever Y has a free orbit. The exact point of the free orbit is that it supplies a genuine zeta factor, not a signed virtual representation.

## Two ways to add marks

* Put Y=[b]^Ω. A fixed coloring is constant on each cycle, giving w_Y(g)=b^c(g) and never zero. A free orbit is a coloring with trivial stabilizer. For S_n, the color multiplicities index the orbits and all colors in a free coloring must be distinct. For example a cubic S3 closure uses weights 27,9,3 at splitting types 1+1+1, 2+1, 3 and the baseline 10P.
* Put Y=Ω^r. Weight is f(g)^r, with f(g) the number of fixed embeddings. A free orbit exists exactly when r reaches the base size, the fewest marked roots determining a permutation. Now the read is needed only at primes with a linear factor. For the same S3 cubic example, r=2 suffices: weights 9,1,0 with baseline 2P, since the diagonal and off-diagonal are the two orbits and the off-diagonal is regular. A faithful action has a base of size at most floor(log₂ |G|), by cutting the remaining pointwise stabilizer by at least a factor two each time.

These minimum marking statements concern a literal free orbit, not impossibility of every analytic criterion with fewer marks. Arbitrary synthetic residue streams have no reason to satisfy the zeta-factor identity above. The test still leaves the actual eventual lower bound on Frobenius primes to be proved.
