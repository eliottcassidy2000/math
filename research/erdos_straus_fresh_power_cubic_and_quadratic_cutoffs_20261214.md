# The exact prefix overlap lowers the fresh-power cutoff to m³

Consider compatible terminal rows in the fixed \(+1\) full-prefix Type II model, with \(m\ge4\), terminal modulus \(D=mY-1\), prefix lcm \(L\), and \(g=\gcd(D,L)\). Write \(D=sq^e\) for any **fresh exact** prime power \(q^e\Vert D\) that does not divide \(L\). The [overlap-square Lucas theorem](https://github.com/eliottcassidy2000/math/blob/7d76f22a13234438ee921adefe0dadd5c1a2e2f7/research/erdos_straus_overlap_square_divisibility_lucas_rigidity_20261214.md) and the [exact prime-layer formula](https://github.com/eliottcassidy2000/math/blob/88ebf952d212af648cfd3269ce0d3d0475d01cf9/research/erdos_straus_small_base_exact_fresh_overlap_and_odd_power_families_20261214.md) give these explicit bounds:

- If \(e\ge3\), then \(D<m^3\).
- If \(e\) is even and the terminal is not a numerator-five Lucas square, then \(D<m^2\).
- Therefore for \(D\ge m^3\), the only successful rows not based on a fresh prime of exponent one are the classified numerator-five Lucas squares.

This improves the previous [\(m^5\) size cutoff](https://github.com/eliottcassidy2000/math/blob/730ec753e93e27c28f7e54e2e2a6b14a3742f3f8/research/erdos_straus_no_fresh_even_powers_multiple_four_numerator_20261214.md). It is a cutoff for fixed-prefix terminal types, not a bound on first-hit rows for unrestricted primes.

**Proof.** Freshness gives \(1\le s<m\); otherwise the least positive multiplier of \(q^e\) in the required progression would occur earlier. If \(q^e\le m\), this already gives \(D<m^2\). Otherwise put \(j_0=\min\{j\ge1:sq^j>m\}\). The exact-layer formula gives \(g=sq^{e-j_0}\), so
\[
   D\mid g^2\quad\Longleftrightarrow\quad e\ge2j_0.
\]
The overlap-square theorem says that a compatible row satisfying this condition is precisely a numerator-five Lucas prime square. In every other compatible case \(e\le2j_0-1\). Since \(sq^{j_0-1}<m\) (it is a unit modulo \(m\)), we get the sharper factor bounds
\[
  D\le s q^{2j_0-1}=\frac{q}{s}\bigl(sq^{j_0-1}\bigr)^2<\frac{q m^2}{s};
  \qquad
  D<\frac{m^2}{s}\quad\text{if }e\text{ is even}.
\]
For \(e\ge3\) the [full-cofactor cube exclusion](https://github.com/eliottcassidy2000/math/blob/366457645e503a59fee2e687e96d24e26c2cec73/research/erdos_straus_full_cofactor_overlap_excludes_large_prime_cubes_20261214.md) forces \(q\le m\). The first bound is then \(D<m^3\). The even bound does not need this extra step.

Finally some prime power must be fresh on any compatible terminal: otherwise \(g=D>Y+1\ge a+c\). Applying the bounds to that power gives the terminal classification above the cubic cutoff. The two estimates expose the actual seam: outside the rigid square case, the prefix must see *strictly less than half* of the fresh exponent. The cutoff comes from the least multiplier at that missing half-layer, rather than bounding all previous row moduli individually.
