# A fixed-order Smith slice realizes arbitrary subset sums

[Gauss's rank-three fixed-order slice](./gauss_rank3_smith_oriented_slices_exact_endpoints_20261212.md) has two separated realizations where forgetting the order fills the gap. Many such slices can be assembled into a connected path whose fixed-order joint read realizes **an arbitrary subset-sum set**. There is no reliance on cancellation of specialized gains, and every seam is used exactly once.

Given positive integers \(d_1,\ldots,d_m\), choose \(C>\max_i(d_i+2)\). Use \(m\) consecutive triples of lanes. In triple \(i\), give the lanes \(2,d_i+1,C\) unit losses, and use both internal adjacent shears with cost 1. Fix their time order to be forward in every triple. Join consecutive triples with one adjacent shear of cost greater than the *entire* determinant order \(D=\sum_i(d_i+C+3)\). Fix a total order on the shears that respects each triple's two internal shears, for example the left-to-right order. Losses can interleave freely. Write \(S_j\) for the sum of the first \(j\) Smith exponents. Then the conditioned read is
\[
              \{S_{2m}: S_m=m\}
                =\left\{\,3m+\sum_{i\in I}d_i:\ I\subseteq\{1,\ldots,m\}\,\right\}.
\]

## Why one triple makes an independent binary choice

For a single forward triple with losses \(a,b,c\) and seam costs 1,1, let \(x,y\) be the two single-crossing costs. Then \(x,y\ge1\) and \(x+y\ge b+2\). The single long crossing has cost \(x+y-b\ge2\), so if the first exponent is 1, one of \(x,y\) must equal 1 and the other is at least \(b+1\). The two cheapest prefix contributions are
\[
 S_2=\min(a+b,a+c,b+c,a+y,c+x).
\]
This is the minor calculation in the above rank-three result: the two crossing terms of the would-be \(x+y\) minor cancel identically in the forward order. With \(a=2,\ b=d_i+1,\ c=C\), the case \(y=1\) gives \(S_2=3\) and \(x=1\) gives \(S_2=d_i+3\). Both cases can be attained: take \((x,y)=(b+1,1)\) or \((1,b+1)\), on the forward strip. Thus the only conditional triples are
\[
                  (1,2,C+d_i),\qquad(1,2+d_i,C).
\]
If the first exponent is not 1, there are no exponent-one entries; regardless, all exponents are at least 1 and at most one exponent per triple can equal 1.

## Independence remains exact on the connected path

All bridge matrices reduce to the identity modulo \(h^{D+1}\), so the full product is congruent there to a block diagonal product. Its Smith list is exactly that of the latter, since the determinant order is \(D\), and the modulus is larger than all possible exponents. Conversely every choice of internal block schedules is realizable with the fixed total shear order, by concatenation in the chosen left-to-right order, or by merging local schedules along any fixed total order that respects each block. Conditioning on \(S_m=m\) forces one exponent 1 from every triple. Since \(C\) exceeds every middle exponent, the next \(m\) positions contain just the independent choices \(2\) or \(2+d_i\), proving the formula.

For example, \(d_i=3^{i-1}\) gives \(2^m\) possible values on a range of size \((3^m-1)/2+1\), a vanishing proportion as \(m\) grows. There are exactly \(2^{m-1}-1\) interior runs of missing integers (for \(m\ge1\)): the lower ternary digit pairs adjacent attainable values, and no run crosses the gap between two such pairs. More generally the conditioned exact-attainment problem for this family is precisely subset sum, and is weakly NP-complete if the lane counts are specified in binary. This is a compressed description; it makes no NP-hardness claim for a unary listing of every unit loss. This is a finite local comparison, not a solid-chart or absolute-shtuka theorem.
