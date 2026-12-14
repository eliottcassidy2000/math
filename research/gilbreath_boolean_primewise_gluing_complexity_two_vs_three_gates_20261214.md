# Boolean primewise gluing has a sharp two-versus-three-gate complexity threshold

The [sparse local carry witness](https://github.com/eliottcassidy2000/abstract-structures/blob/9e2393a520b9497adf540fffe22c82d23f50a878/cards/marked-ray-escape/pascal-carry-shortest-path-sparse-witnesses.md) finds an optimal address at one prime and shows that two such addresses may be incompatible. We can locate the exact complexity boundary even before any higher-order gate interactions. Everything below uses **one physical comparison layer and fixed nonnegative integer sources** in a frozen Pascal cone. We do not assert that actual prime rows can be prescribed this way.

## Affine local valuation tests are clauses

For a fixed affine integer response F(m)=c+Σ a_i m_i on Boolean gates, its minimum p-adic valuation is the minimum ν_p of its affine coefficients, unless it is identically zero. Indeed, after dividing by the minimum p-power, either F(0) is a unit, or some one-coordinate toggle makes it a unit. A pinned gate simply changes the constant before this normalization. Thus attaining the optimal local valuation is exactly the test that a normalized affine form be **nonzero mod p**.

If each requested test depends on at most two marked sites after reduction, list its forbidden assignments on those sites; exclude each by a unit or binary clause. This is an exact 2-SAT decision and witness algorithm. It requires the valuation normalization at *each* prime or output, not just a count of how many physical gates exist. Tests with more sites are not captured by this algorithm in general.

**Allowing three relevant sites makes the simultaneous decision NP-complete**, even for one scalar response with all local minima zero, distinct odd primes, and only one physical marked layer. The counting version is parsimonious from counting satisfying assignments. There is also a version at a single fixed prime 5 if one is given multiple weighted scalar reads of the same switch board.

## Realize the reduced affine forms by a single shared physical layer

Take a+1 comparisons from the source row to the wall, with flat comparisons except marks on backward layer a immediately next to the source. In the standard all-positive source gauge the wall polynomial is
```
F(m) = Σ_(j=0)^a binom(a,j) (w_j+w_(j+1)) (1−2m_j),
```
pinning unmarked gates to m_j=0. In the raw signed-difference chart the same formula holds with the predictable alternating gauge on source coordinates; nonnegative raw source entries can be realized by choosing the corresponding signed-gauge residue representative before adding a common modulus to each raw coordinate. Thus the realization can be taken positive in the physical input convention, not just a choice of signs for each path. 

Let n be the number of variable gates, and keep one extra gate unmarked. At odd primes p>a, every binomial coefficient in this layer is invertible. The adjacent sums w_j+w_(j+1) can be assigned arbitrary residues simultaneously: set w_0 arbitrarily and solve successively for w_1,...,w_(a+1). Therefore the variable coefficient at every marked gate is arbitrary modulo p, since −2 is a unit. The unmarked gate independently sets the constant term. Repeat this prescription at all the primes and use CRT only on the fixed sources, **not** on the Boolean marks. The resulting integers have bit length polynomial in the list of clocks. There are sufficiently many primes >a of polynomial size, obtainable by sieving a polynomial range. 

For the fixed-5, multiple-read variant choose a=5^s−1 with a+1≥n+1 the smallest such power. Every binomial coefficient in that layer is a unit mod 5 by Lucas. Supply one positive source vector for each read, with the same marked sign layer. This allows independent prescriptions of each affine probe mod 5 on the same physical Boolean address.

## Exact reduction and two useful limitations

Given a 3-CNF formula, for clause j choose its clock p_j>max(a,3), and prescribe the scalar response mod p_j to be the sum of that clause's Boolean literal values (negated literals are 1−m). This is an affine form on at most three sites. It is nonzero exactly when that clause is satisfied, and each nonempty clause can individually attain a unit. Thus all local minima are zero in these weighted cones, and the set of shared witnesses is exactly the original satisfying assignments. The modular tests can be checked in polynomial time, proving NP-completeness; the same witness bijection proves the counting assertion. At the shared prime 5 use separate source probes and the same literal sum. There is no path interaction between different variables in these examples; the difficulty is *reusing the same address across the tests*.

A polynomial-time clique is not the same as a bounded local-consistency certificate. Even in the solvable two-site regime, the chain x_1, (not x_i OR x_(i+1)) for i=1,...,n−1, not x_n is minimally unsatisfiable. Every proper subfamily is compatible, and its size is unbounded. With a different clock for every clause it gives actual weighted Pascal instances of this phenomenon. Thus iterating a bounded number of primewise compatibility checks cannot in general establish a common Boolean lift.

The result does not place the actual prime wall, arithmetic descent, or any proposed global shtuka in a complexity class. It gives an exact boundary for this finite one-layer gluing model and a positive decision rule for the two-site regime.

Three unrelated archive routes: [prime-torsion clock leaks](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-clock-leaks-are-prime-torsion-s701.md) motivate distinguishing CRT on coefficients from CRT on physical labels; [finite inertia and integer Bernstein capacity](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/finite-inertia-compression-zeta-to-cross-shell-AMM-and-LRC-kps-S169.md) distinguish rank from an actual integer lift; and [spectral slack versus covering radius](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/both-covering-min-columns-are-the-cycle-spectral-slack-ramanujan-and-covering-radius-opus-20260630.md) motivate treating local witnesses and total coverage as different objects. None is used as a proof of the reduction.
