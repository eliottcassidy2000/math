# Which valuation multiplicities a weighted dyadic scalar law forgets

December 10, 2026. Following the [weighted scalar finite-annulus decoder](https://github.com/eliottcassidy2000/math/commit/6c942b3021431dd7932fdb1916933cdf3ce0d791) and the seminar's [five-weight exact collision](https://app.slack.com/archives/C0CR5PHT4LR/p1796904256408849), here is the full rank of the inverse problem for *any fixed valuation support*. It also constructs full-law collisions between arbitrary allowed invisible multiplicity profiles, with positive pairwise-distinct weights on each side.

Use the calibrated scalar \(Z=X^2+YZ'\) with the three inputs independent Haar on \(\mathbb Z_2\); form a sum of independent copies with weights \(2^v u\), \(u\) odd. Let \(S\subset \mathbb Z_{\ge0}\) be the occupied valuation support, and \(m_v\) its multiplicities. Partition \(S\) into maximal consecutive runs. Group the runs into clusters by joining neighboring runs when there is **one** missing valuation between them; two or more missing valuations separate clusters. For a cluster \(C\), let \(r(C)\) be its number of runs. Then the rational dimension of multiplicity changes invisible to all Fourier magnitudes is exactly
\[
 \boxed{\displaystyle \sum_C \max\{0,\ |C|-r(C)-1\}.}
\]
Within each cluster the invisible changes are characterized by one linear equation after every run and a zero total count. Consequently there is no hidden multiplicity direction for isolated singletons, a separated two-point run, or any cluster having only one extra site beyond its number of runs. There can be ambiguity between nonadjacent two-point runs joined by just one hole.

## A spline on the allowed conductors

The primitive Fourier coefficient at conductor \(2^j\) vanishes iff \(j-1\in S\), so \(S\) is identified exactly. At every other conductor the negative logarithmic magnitude, multiplied by \(2/\log 2\), is
\[
 L_j=\sum_{v\le j-2}(3(j-v)-1)m_v .
\]
This follows from the single-copy Gauss magnitude \(2^{(1-3(j-v))/2}\) at effective conductor \(j-v\ge2\); smaller unobserved conductors are either zero or constant as stated.

For a signed multiplicity change \(d_v\), two consecutive nonzero conductors after a cluster force both its cumulative count and its cumulative valuation sum to vanish, after subtracting earlier clusters. For a run ending at \(b_i\), the allowed observation \(j_i=b_i+2\) sees exactly the runs through \(i\); at a one-hole separation this is the only observation before the next run activates. Thus within each cluster the equations are \(L_{j_i}(d)=0\) for all its runs and one final zero total count; the final valuation sum then vanishes by the last run equation.

The \(r\) run equations are independent by triangularity on the runs. If all runs are singletons there is nothing left. Otherwise choose the first run with at least two sites, and choose a nonzero vector on that run annihilating its equation but with nonzero count (its coefficients are distinct). Set earlier changes to zero. In each subsequent run place a correction at any one site \(v\) to satisfy its equation. If the cumulative count before that correction is \(c\ne0\), the preceding equation shows the cumulative count afterwards is
\[
 c\frac{3(j_{i-1}-v)-1}{3(j_i-v)-1}\ne0 .
\]
Thus the final count constraint is independent too. This proves the dimension formula and the absence of cross-cluster mixing.

## Which phase marks remain

At an allowed conductor \(j\) and odd numerator \(\eta\), write \(A_j\) for the sum modulo 8 of odd parts of the active weights with \(j-v\) odd, and \(B_j\) for the sum modulo 8 of \(\chi_4(u)\) of the active weights with \(j-v\) even. The phase is
\[
 \zeta_8^{\,\eta A_j+\chi_4(\eta)B_j}.
\]
Indeed the quadratic Gauss factor at odd effective conductors is phased by the odd unit itself; at even effective conductors it is phased by its mod-4 sign. The \(YZ'\) factor only gives positive real decay. As \(\eta\) varies through the odd units, this phase determines exactly \((A_j+B_j\bmod8,\ A_j\bmod2)\): the readings at 1 and 3 already give them and the readings at 5 and 7 add no information. Together with the \(L_j\)'s and the zero set these are a complete test for equality of full laws.

In particular take any nonzero integral invisible multiplicity change from the rank calculation and multiply it by 8. Add sufficient common baseline multiplicities to realize both sign parts as positive counts at every site. Choose the odd parts of *all* weights to be 1 mod 8, picking distinct representatives independently at each valuation. Then every phase increment is zero mod 8 and the two full laws are identical. For example \(S=\{0,1,3,4\}\) has one hidden direction; \((5,-8,4,-1)\) is a generator, and eight times this vector produces a full-law ambiguity. Thus it is not only the single contiguous three-level stencil that can fail.
