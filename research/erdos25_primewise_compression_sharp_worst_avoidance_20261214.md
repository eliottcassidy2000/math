# Primewise compression gives the exact worst avoidance density in Erdős #25

For any fixed set of moduli M, let A₀ be the Haar set of profinite integers divisible by none of those moduli. For **arbitrary** residues and **arbitrary** finite activation delays T_m≥m, the upper natural density of their survivor set is at most μ(A₀). This bound is sharp as a natural density over choices of residues and delays. In particular,
```
every choice of residues and delays covers density one
if and only if the zero-residue profinite union has Haar measure one.
```
No restriction on prime powers or prime-support overlap is needed. This does not settle existence of natural or logarithmic density for all fixed choices in the positive-survival case.

## Compress each prime fiber, not the row counts

Take finitely many forbidden cylinders and hold all prime coordinates except p fixed. The other coordinates select a sublist of cylinders that are eligible in this fiber. Each eligible cylinder forbids either the whole p-fiber (if its m is coprime to p) or one p-adic ball of mass p^(−v_p(m)). Their union has mass at least the largest of those masses. Move all p-adic balls to be centered at zero, without changing the other coordinates. They become nested, so their union in **every** fixed fiber has exactly that largest mass. Thus this operation can only shrink the forbidden union. Iterate over the finitely many relevant prime coordinates. At the end every row is zero modulo m, and its survivor measure is at least the original survivor measure. This is an arrangement extremum, not an independence approximation.

Any finite prefix of delayed rows has asymptotic density equal to its unactivated period measure; activation changes only finitely many integers for that prefix. The full survivor is contained in each prefix survivor. Comparing every prefix to its zero-residue version and applying continuity from above to the latter proves the upper bound.

## Sharp attainment without a natural-density theorem for arbitrary delays

Enumerate the moduli m₁,m₂,… and let L_j=lcm(m₁,…,m_j). Use zero residues, with increasing finite activation times T_j≥max(m_j,j L_j,T_(j−1)+1). At a cutoff X with j active rows, every actual hit is a hit of the full period of those first j cylinders; its relative discrepancy from their Haar measure is at most L_j/X≤1/j. Conversely the hits from any fixed prefix have their Haar density as X→∞. Thus the whole union converges in natural density to the zero-residue Haar mass. The same slow-activation attainment works for any fixed labels, but alignment is needed to maximize that mass.

For the polynomial-root subclass, if every selected local congruence is solvable at its required precision, alignment can use one coherent p-adic root of the polynomial rather than zero for each prime (when there is one fixed polynomial). Pick a root at maximal depth if bounded; if unbounded use compactness of the nested nonempty root sets. All p-balls around that common root are nested and have exactly the same measure as the centered balls. Thus the extremum and the density-one coverage criterion also hold when each row is required to choose one root of that polynomial.

Compare the [divisor-energy criterion](https://github.com/eliottcassidy2000/math/blob/21bd9425cde0bb80e65e8b6141c481ca4565c25b/research/erdos25_divisor_energy_unbounded_prime_supports_20261214.md): it certifies full coverage in some support families. Compression supplies an exact reduction for the question of full coverage under **all** residue choices, whether or not that energy test is sharp. It leaves the original existence question at intermediate Haar mass intact.
