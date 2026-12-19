# One affine clock controls all unramified levels of a constant Frobenius equation

Let A be any matrix in M_r(Z_p) and c∈Z_p^r. At precision k consider
```
A z − σ(z) = c
```
over the integers of all finite unramified extensions, modulo p^k. The [cyclic Smith test](./absolute-shtuka-cyclic-frobenius-smith-and-solution-count.md) counts solutions at individual degrees. The stronger assertion is that all levels have a *single compatible coordinate model*. There are trace-normalized normal bases, compatible under field inclusions and precision reduction, in which the union of solutions at precision k is equivariantly identified with the periodic part of the finite affine map
```
T_k(x)=Ax−c   on (Z/p^k)^r.
```
Solutions in degree e correspond to Fix(T_k^e), and Frobenius itself corresponds to T_k. Thus each point's least residue degree is its exact period, not merely a divisor of a possible Smith return order.

## Choose compatible generators, not separate normal bases

Write O_e for the degree-e unramified ring of integers. A generator θ of a normal integral basis in O_f has trace to O_e, for e|f, again a normal generator: modulo p, its e conjugates are the sums of disjoint groups of elements of a finite-field normal basis, hence independent. Lift along degrees preserving any previously chosen θ_e as follows. The trace of a preliminary θ_f is a normal generator; an element of Z_p[C_e]^× takes it to the desired θ_e, because each normal basis freely generates O_e over that group ring. The quotient map Z_p[C_f]^×→Z_p[C_e]^× is surjective. To see this directly, take a polynomial representative of the desired unit and adjust modulo p by a multiple of X^e−1 to be nonzero at every irreducible factor of X^f−1 that does not divide X^e−1, using CRT. It is already a unit at the shared factors. Lift this adjustment integrally, keeping the image in Z_p[C_e] unchanged. The resulting element is a unit by invertibility modulo p. Apply it to θ_f. Choosing along a cofinal divisibility chain of degrees, starting at θ_1=1, gives generators for all e by trace, with compatible inclusions and absolute trace one.

For fixed degree e, write z=Σ z_i σ^iθ_e. Since c is constant and the generator has trace one, all its basis coefficients equal c. The original equation reads z_(i−1)=Az_i−c. The first coordinate z_0 therefore determines the full solution and must satisfy T_k^e(z_0)=z_0; Frobenius takes it to z_(−1)=T_k(z_0). Under O_e→O_f the coordinates repeat periodically because θ_e is the sum of every e-th conjugate of θ_f. The distinguished first coordinate is unchanged. It also reduces literally modulo p^(k−1). This proves the compatibility assertion, including for singular A, without selecting an unrelated basis at every degree.

## A Jordan block with exact all-level delay

Take A=I+J with J e_i=e_(i−1) for i>1 and J e_1=0, and c=e_r. Set b=floor(log_p r). Then at precision k≥1 the exact least degree is
```
p^(k+b),
```
and every solution in that degree has that full orbit length. There are p^(rk) solutions and p^((r−1)k−b) Frobenius orbits; all solutions lift at the next minimal degree with p^r choices, while each orbit has p^(r−1) successor orbits.

Indeed for an iterate m,
```
T^m(x)−x = Σ_(j≥1) binom(m,j) J^j x − Σ_(j≥0) binom(m,j+1) J^j e_r.
```
Write a=v_p(m). For 1≤i≤p^a we have v_p(binom(m,i))=a−v_p(i), by binom(m,i)=(m/i)binom(m−1,i−1) and the latter factor being a p-unit (compare the valuations in its numerator and denominator). If a<k+b, choose u=min(a,b) and read coordinate r−p^u+1. Its forcing term has valuation a−u<k, while all terms involving x have indices j≤p^u−1 and valuation at least a−u+1. The defect cannot cancel. If a≥k+b, every binomial coefficient appearing has valuation ≥k, so the entire affine map is the identity at that power. Thus every base point has precisely the same period p^(k+b). Ordinary reduction gives all p^r lifts of any base point; comparing period sizes gives the orbit branching. There is a compatible infinite tower but no finite unramified degree suffices at every precision.

## Archive connections

- [Paley root-line quotient](../05-knowledge/results/nemenyi_paley_root_line_quotient_mod3_rank_and_smith_20261212.md) shows why the defining-prime reduction needs its native coordinates rather than a real-rank model. Here trace-compatible normal coordinates also preserve the p-primary digits exactly.
- [Marked frieze and Collatz reset](../05-knowledge/results/frieze_collatz_reset2_20261007.md) keeps an evolving initial coordinate as part of a guarded return. Here a single marked coordinate survives every level and computes the next return by a literal affine update.
- [Optimal scalar tower](./absolute-shtuka-optimal-unramified-tower-and-frobenius-orbits.md) distinguishes solving higher digits from compatible transport. The Jordan example supplies a branching orbit tower, not the scalar constant-orbit-count pattern.

This is a constant-coefficient linear local model with c in the Frobenius-fixed ground lattice. No analogous field-independent affine return is asserted for arbitrary inhomogeneous coefficients, nor does the construction give global arithmetic descent.
