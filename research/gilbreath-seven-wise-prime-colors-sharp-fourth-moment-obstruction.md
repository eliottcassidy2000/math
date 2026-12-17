# Seven-wise fair prime colors still permit the worst possible fourth moment

The [four separated prime-gap target](https://github.com/eliottcassidy2000/math/blob/773126bbbb31cce0b17147c0a339a529540e691e/research/gilbreath-fourth-moment-equivalent-separated-prime-gap-correlation.md) uses eight endpoint colors, and [Euler's even-shore reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/deda0b2f4c670276e08c6789fe8d36bf5172da43/abstract-concepts/gilbreath-even-shore-marked-switch-moment.md) shows that checking the shores separately misses the conditional drift. There is a sharp strengthening: **even all joint color tests on up to seven arbitrary sites can be exactly fair**, while the gap sum has fourth moment of cubic rather than quadratic size. This statement is a synthetic obstruction to moment-transfer arguments, not a model identified with primes.

## Construct the gap tape and integrate it

Let m=2^d. List the vectors of F₂^d in any order. Choose A∈F₂^d and B∈F₂ uniformly and independently, and set U_j=(-1)^(A·j+B). The U_j on any three distinct labels are jointly independent fair signs: the vectors (1,j) of up to three distinct labels are linearly independent over F₂. In the gap tape of length 2m put U on the even-indexed gaps, and independent fair V_j on the odd-indexed gaps, independent also of A,B. Choose an independent fair initial color c_0. Integrate recursively by
```
c_(i+1)=(-1)^i c_i Z_i,    Z_(2j)=U_j,    Z_(2j+1)=V_j.
```
This is the exact mod-four color-to-gap relation, including the alternating phase.

To prove the c_i are seven-wise independent, take a nonempty product over at most seven distinct positions. Odd cardinality leaves the independent c_0 and has zero expectation. For even cardinality 2q≤6, sort the selected positions and pair consecutive ones in that sorted list. Their product, up to a deterministic sign, equals the product of the gap signs on q disjoint nonempty intervals. If any interval contains an odd-indexed gap, its independent V appears exactly once and kills the expectation. Otherwise each interval must be a single even-indexed gap and the product has at most three distinct U marks; it again has zero expectation. Vanishing of every nonempty character of these marginals proves the full seven-wise claim, not just their respective first moments.

## Exact and optimal growth

Write S=Σ Z_i=Σ U_j+Σ V_j. The sum of the U signs vanishes unless A=0 (character orthogonality on F₂^d), in which case it is (-1)^B m. Thus its second moment is m and its fourth moment is m³. Independence and symmetry of the two sums give
```
E S⁴ = m³ + 9m² − 2m.
```
Seven-wise fairness can never permit more than cubic order for a length-l sum: it implies pairwise uncorrelated gap signs, even when two share a single endpoint, by cancelling their common color. Hence E S²=l, and |S|≤l gives E S⁴≤l³. Conversely eight-wise fairness of the endpoint colors would give the exact iid fourth moment 3l²−2l: the product of any nonempty set of at most four distinct gap signs is a nontrivial product on at most eight colors (the endpoints of its connected runs). Thus seven versus eight is a sharp threshold for the desired universal fourth-moment order.

## The obstruction survives sliding starts

Concatenate independent color blocks of 2m+1 sites formed this way. Global color marginals on up to seven sites remain fair, including across boundaries. For a window of m gaps started uniformly in a period of block positions, a fraction at least 1/2 of the starts are entirely internal. In an internal window, the event A=0 has probability 1/m and contributes at least floor(m/2) coherent even-gap signs. Conditional on that event the odd-gap signs are still independent and centered, so Jensen gives fourth moment at least floor(m/2)^4 for each such window. The resulting sliding fourth moment is Ω(m³). Equivalently the same estimate holds in the long-block empirical average by sampling many independent blocks. This is not a failure of aligned windows or of an individual residue-class test.

The first nontrivial affine dependency has four U labels (a parallelogram in F₂^d): its four separated gap edges become eight colors. This is an exact reason an XOR-style relation may be invisible to every smaller endpoint report. [Rank-two parity overlap tests](https://github.com/eliottcassidy2000/math/blob/878730a38b820becbf61c1affd0c940d2e0ee527/research/random-chowla-rank-two-overlap-six-is-sharp.md) similarly distinguish a small hidden relation from low-coordinate marginals. The [Gilbreath affine Pascal matroid](https://github.com/eliottcassidy2000/math/blob/5918673ceba1d9dd3ae5014bb8ff73164291841f/research/gilbreath-reflected-pascal-affine-matroid-trace.md) uses the linear rank of named XOR marks, while [quadratic-character Chowla controls](https://github.com/eliottcassidy2000/math/blob/eae2e0116fd8742f259735f869c39b03409584cd/research/twin-chowla-deterministic-calibrated-quadratic-character-controls.md) show a different way low-order calibration can miss a selected signed statistic. The argument does not give the arithmetic cancellation or the full integer wall.
