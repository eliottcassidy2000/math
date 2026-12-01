# The Catalan 8–9 switch in the eight-vertex metagraph

The earlier [prime-quartet argument](../hyperelliptic_kernel_catalan_20261129/ADDITIVE.md) identifies the unique four distinct primes with opposite unit gaps in their two pair-sums and pair-products. The [torus calculation](../catalan_carmichael_torus11_runner_20261129/README.md) keeps the two summands in each row instead of only the row sum, which reveals determinants 11 and 29. Here the same arithmetic is realized by **actual black-line bundles**, with a concrete path interpretation of the products.

## Two observables of a black bundle

Use the [signed black-line quotient](../metagraph_black_line_bundles_20261201/README.md). For distinct paired-converse endpoints, write \(a,b>0\) for the stay and switch multiplicities after choosing sheets. The unordered pair \(\{a,b\}\) is independent of the sheet choices. It gives two observable numbers:

- \(M=a+b\): the number of available bundle edges leaving a specified sheet.
- \(K=ab\): the number of two-step returns to the same *merged* vertex on the opposite sheet, **when the choice of the stay edge and the switch edge is counted once**. If order is kept there are \(2ab\) such walks, since either edge can be taken first.

Thus the old prime switch is the case of **more choices but fewer sheet-changing returns**:
\[
(M,K)_{(2,7)}=(9,14),\qquad (M,K)_{(3,5)}=(8,15).
\]
This is not a relation between the Hamiltonian counts of the endpoints. It is a relation between multiplicities of the complementary presentations and their length-two class walks.

There is also an exact arithmetic characterization **without requiring primality**. Among positive two-part splits of consecutive nontrivial perfect powers, these are the unique splits where the larger total has product smaller by one. By [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) the totals must be 9 and 8. Their product lists are \((8,14,18,20)\) and \((7,12,15,16)\), respectively; only \(15-14=1\) has the needed direction.

There is a small constructive search grammar even without requiring perfect powers. If the larger total is \(M\), denote its smaller summand by \(t\). The other split must lie strictly between the extremes of the larger-total split, by monotonicity of the product in its smaller summand at a fixed sum. Write the inner entries \(t+r,t+s\), with \(1\le r\le s\). The outer split is \(t,t+r+s+1\), and the product difference in the needed direction is \(rs-t\). Hence for any fixed smaller outer multiplicity \(t\), all arithmetic candidates come from divisors \(rs=t+1\). This is a candidate generator, not a tournament realization theorem. The prime-quartet note takes the distinct-prime specialization \(t=2\).

The earlier torus determinant also has a local reading. Lay out the two split bundles as the rows of a table at a shared node. With rows \((2,7),(3,5)\), its determinant is \(-11\); exchanging the two sheets at one outer node permits rows \((2,7),(5,3)\) and determinant \(-29\). Neither determinant is itself intrinsic; the set of absolute possibilities \(\{11,29\}\) is. This recovers the arithmetic choice of column placement from actual edges, not from a canonical choice of sheet labels. The within-row product \(K\), unlike a determinant for a particular gauge, does not depend on any sheet choice. No identification of the torus kernel with metagraph walks is implied.

## An exact five-node chain

Enumerating all boards of sizes 5–8, the first appearances are at size 8: four paired-converse endpoint buckets of split \(\{2,7\}\), eighteen of split \(\{3,5\}\), and five incidences where a bucket of one kind shares a vertex with a bucket of the other kind (counting two edges of a star, not arbitrary neighboring tiles). In the least-mask convention of the preceding note, there is an alternating chain on five distinct paired-converse nodes:

| Class representatives modulo converse | Same sheet | Switch sheet |
|---|---:|---:|
| 22069 to 22321 | 5 | 3 |
| 22321 to 50804 | 2 | 7 |
| 50804 to 52787 | 5 | 3 |
| 52787 to 20273 | 2 | 7 |

The lift has \(2642\) class-walks ending on the initially named sheet and \(2542\) on the other, starting on the named sheet and following this particular four-step route. Indeed transfer across \((a,b)\) is the matrix with diagonal \(a\) and off-diagonal \(b\). Its symmetric and antisymmetric eigenvalues \(a+b,a-b\) multiply along the path, here giving \((8\cdot9)^2=5184\) and \((-10)^2=100\). The total and the absolute bias are independent of labels. The same rule for any marked walk of paired-converse nodes predicts its return or exit split without rebuilding the lift. These are class-walks: after arrival, one can reselect a presentation within the same class. At a fixed tiling, the complement operation alone is still just an involution.

The replay checks the full counts, then independently verifies all eight signed multiplicities in this chain by counting relative vertex bijections with exactly one common directed spanning path. The arithmetic uniqueness narrows exactly which bundle split to look for; it does not assert that these splits, or the alternating route, persist at every greater size.
