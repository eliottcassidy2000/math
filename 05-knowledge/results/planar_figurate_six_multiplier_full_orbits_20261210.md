# The six small multipliers for the three planar figurate families
December 10, 2026. Use the same multiplier set \(2,3,4,8,9,27\) as the [solid-number dictionary](https://github.com/eliottcassidy2000/math/commit/ef83b73af6e38fd88f52125616d5a9e60e780fbe) and [four-simplex dictionary](https://github.com/eliottcassidy2000/math/commit/d9c3bf76619fafa66a54e29e1807d52cce6d1b70). In the quadratic families one can give **all** pairs, not just a finite initial sample. Here a displayed pair is the least positive input; every nonempty entry has infinitely many pairs.

| Multiplier | Triangular | Squares | Hexagonal |
|---|---:|---:|---:|
| 2 | \(3\to6\) | none | none |
| 3 | \(1\to3\) | none | \(15\to45\) |
| 4 | none | \(1\to4\) | none |
| 8 | \(15\to120\) | none | \(15\to120\) |
| 9 | none | \(1\to9\) | none |
| 27 | \(55\to1485\) | none | \(324415\to8759205\) |

The last hexagonal pair comes from indices \(403\to2093\). In particular, the hexagonal parity filter does not just delay all nontrivial multipliers by the same number of Pell steps.

## The complete orbit rules

Write the centers as \(x,y\), with output/input values \((x^2-1)/8,(y^2-1)/8\). The centers are positive odd for triangular numbers, and both must be \(3\bmod4\) for hexagonal numbers. For nonsquare \(R\), solve
\[
 x^2-Ry^2=1-R.
\]
For a listed seed \((x_0,y_0)\), the \(k\)-th pair is obtained by multiplying \(x_0+y_0\sqrt R\) by the listed unit to the power \(k\). Retain the indicated exponents and discard zero inputs.

| \(R\) | Unit | Seed | Triangular exponents | Hexagonal exponents |
|---|---|---|---|---|
| 2 | \(3+2\sqrt2\) | \((1,1)\) | all | none |
| 3 | \(2+\sqrt3\) | \((1,1)\) | all | \(k\equiv2\bmod4\) |
| 8 | \(3+\sqrt8\) | \((1,1)\) | even | none |
| 8 | \(3+\sqrt8\) | \((5,2)\) | odd | \(k\equiv1\bmod4\) |
| 27 | \(26+5\sqrt{27}\) | \((1,1),(109,21)\) | all | \(k\equiv2\bmod4\) |

Here exhaustiveness follows by elementary descent, not by an assumption about orbits of negative norms. For a unit \(u+v\sqrt R\), inverse multiplication gives \((ux-Rvy,uy-vx)\). Its second entry is positive since \(x<\sqrt R\,y\) and \(u>v\sqrt R\). For \(R=2,3,8\), above \(y=2\) its first entry is positive and its second is smaller than \(y\), directly by \(x^2=Ry^2+1-R\). The unit for 8 toggles the parity of \(y\) but keeps \(x\) odd; allowing both parities during descent gives the extra seed \((5,2)\). For \(R=27\) the same strict inequalities hold for \(y\ge27\), and the inverse preserves oddness. Directly testing the odd \(1\le y\le25\) gives just \((1,1),(109,21)\). Iterating all seeds generates all the relevant pairs. Reducing their recurrences modulo 4 gives the table's exponent filters (for 3 and 27 the same mod-4 transition acts on the same initial residues).

For the remaining multipliers \(4,9\), the [planar square-multiplier theorem](planar_figurate_square_multiplier_pell_dictionary_20261210.md) excludes both prime-power bases from triangles and hexagons. A positive integer ratio between squares is itself a square, so the square column consists exactly of 4 and 9, each with unrestricted positive square input.

This compares the arithmetic of the triangular, square and hexagonal quadratic families with the solid and simplex multiplier tables. It does not identify the families with the geometry of the corresponding plane tilings or prove a covering theorem.
