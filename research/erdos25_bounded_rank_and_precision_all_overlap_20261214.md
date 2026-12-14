# Erdős #25: bounded outside rank and precision, without overlap restrictions

**Theorem.** Fix a finite core of primes with bounded precision. In the [activated Erdős #25 sieve](https://www.erdosproblems.com/25), suppose each row uses at most k primes outside the core and every outside exponent is at most E, for fixed k,E. For arbitrary residue labels, arbitrary support overlap and arbitrary finite delays T_m≥m, the avoidance set has natural density equal to its unactivated Haar mass.

**Polynomial-root corollary.** Fix a finite list of nonzero integer polynomials. If every row is a root class of a listed polynomial and the number of distinct outside primes per row is bounded, **no exponent restrictions are required**, either in or outside the core. Repeated factors are permitted. In particular all bounded-rank squarefree rows admit arbitrary labels, with no polynomial assumption. This does not settle unrestricted Erdős #25 or arbitrary labels at bounded rank with unbounded outside precision.

The starting point is the [two-outside-prime packing theorem](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md). In higher rank it is not enough to charge one shared prime: two rows can be nested in opposite directions at different primes. We charge the **entire addressed overlap at its coordinatewise shallower precision**.

## Pack under all addressed partial-overlap capacities

Condition on a stratum modulo a fixed core modulus B. Keep only compatible rows. As in the rank-two theorem, in the parameter (n−c)/B a surviving row e is a product of addressed outside balls with Haar mass w_e=1/u_e, where u_e is its outside part. A pure-core hit makes the stratum eventually empty; otherwise every row has at least one outside prime.

For every nonempty outside set S of size at most k and every addressed product ball U on S of depths 1 through E, impose the finite-prefix packing capacities
```
0≤x_e≤w_e,
Σ_(e: S⊆supp(e), A_e restricted to S ⊆ U) x_e ≤ μ(U).
```
Only finitely many capacities meet a finite prefix. Each row belongs to at most Q=(E+1)^k−1 of them: at each coordinate omit it or choose an ancestor at one of at most E positive depths.

Let Z=Σ_e (x_e/w_e)1_e and W=Σ_e x_e. If the supports of e,f are disjoint their covariance is zero. Otherwise put S=supp(e)∩supp(f). Ignore incompatible pairs, whose covariance is nonpositive. At each shared prime the two compatible balls are nested; let U_p be the shallower of the two. Then the normalized joint term before subtracting its mean product is exactly
```
x_e x_f / μ(U),     U=product_(p∈S) U_p.
```
Indeed the joint measure on a shared coordinate is the smaller ball's mass, and dividing by the product of the two individual masses leaves the reciprocal of the larger mass. Now fix f and group e by S,U. The product U is an ancestor restriction of f, so there are at most Q such groups. Every contributing e is inside the capacity on the same S,U, including e=f when it occurs. Hence the group costs at most x_f, and
```
Var Z ≤ Q W.
```
In particular this treats crossing nestings and identical supports in the same calculation. If the supremum of packed mass over finite prefixes is infinite, Chebyshev makes finite-prefix Haar avoidance arbitrarily small. After the finitely many delays each such prefix is periodic, so this stratum has zero arithmetic avoidance density.

## Bounded mass gives a summable cover, and rank induction closes

If the supremum is finite, LP duality on each finite prefix gives nonnegative charges on individual rows and on the addressed partial balls above, of uniformly bounded cost. Costs are the charges times the row or ball masses. Each row is covered to total charge at least one by at most Q+1 objects. Clip charges at 1 and take a diagonal subsequence over prefixes. A row's object list is finite, so the limit is feasible, and every finite partial cost is bounded by the same bound. Select objects of charge at least 1/(Q+1): they cover every row and their total mass is finite.

Retain a finite prefix of chosen individual rows and chosen partial balls. For a chosen ball retain **its original incident rows**, not the ball as an activated rule. Enlarge the core by all primes of the finitely many chosen partial balls, to precision E on the new primes. Every such incident row has at least one originally outside prime moved to the core, and therefore at most k−1 outside primes remain. By induction on k this retained subsystem has natural density equal to its Haar survivor mass; finitely many separately retained rows impose only a periodic restriction after their finite delays (refine the conditioned core strata if needed; equivalently carry a fixed periodic restriction throughout the induction). The base k=0 is periodic.

For omitted row hits up to physical X, a covering partial ball has modulus v dividing the original row modulus, so v≤m≤X by activation. Its count, even with the extra core condition omitted, is at most X/v+1≤2X/v. Individual selected rows obey the same bound. Thus the upper arithmetic mass of what was omitted is bounded by a fixed factor depending on B times the summable cover tail; its Haar mass obeys the direct union bound in the stratum. Let the prefix grow and squeeze. Averaging the finitely many strata proves the theorem. This proof uses only finiteness of the initial core precision: it does not assume any support graph or uniform delay bound.

## Polynomial-root approximation

Let μ be the largest factor multiplicity across the fixed polynomial list. Outside a fixed finite bad prime set, a valuation ≥μ+1 at p entails a simple factor root at precision at least p². By the [harmonically thin edit bound](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md), discarding all rows of exponent >μ at primes p>Y costs O_F(Σ_(p>Y) p⁻²) in upper arithmetic density and Haar mass, which tends to zero. Bring the finitely many primes p≤Y and the bad primes into the core. Truncating their precisions then costs arbitrarily little: for a nonzero polynomial, the decreasing p-adic conditions F(x)=0 mod p^j have limiting measure zero, since the polynomial has only finitely many p-adic zeros. These are fixed periodic exceptional sets at any fixed j. The remaining system has outside exponent bound μ and bounded outside rank; apply the theorem and squeeze. Both the size-dependent activation and any further finite delays remain allowed.

**Scope and transfer.** The [sparse-exception charging atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) separates rare events from their raw witness count. Here capacities price *joint* addressed restrictions, and the rank drops only after a chosen partial restriction is made part of the observed core. The factor Q is the price of having finitely many precision ancestors per row. For arbitrary high exponents and k≥3, this argument alone does not make Q uniform.
