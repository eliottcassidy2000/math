# A quadratic fixed field gives an exact two-line erasure model in degree six

**PROVED for a fixed rank-three Frobenius witness.** The [prime-degree Fano example](https://github.com/eliottcassidy2000/math/blob/8df56f561905fe0a29747d7bcc5352d4e4eb0c07/research/ramanujan_project11_rank_three_fano_erasure_obstruction_20261215.md) and [the rank-two phase-load rule](https://github.com/eliottcassidy2000/math/commit/66b1bba29e78633ba0dbf66b25b2e4d08cd017ac) distinguish two reasons a read can lose rank. Here is an exact composite-degree sector: two actual affine carrier lines, no coincident projective rows, and an explicit same-rank comparison.

## Two phases, exactly two bad triples

Let L=F_(p^6), E=F_(p²), and consider a three-coefficient row which after common scaling is (1,a,b), where a has full degree six and b=u+v a with u,v in E, not both in F_p. The normalized row has prime-field rank three: if b were an F_p-linear combination of 1 and a, subtracting those expressions would give a nontrivial E-linear relation between 1 and a or force u,v to be prime-field scalars. It has E-rank two.

Mark all six Frobenius exponents j=0,...,5. Its affine point is
```
(A_j,B_j)=(a^(p^j), b^(p^j)).
```
For even j the three points lie on B=u+v A; for odd j they lie on B=u^p+v^p A. These two lines are distinct. If they meet in the affine chart their intersection has A in E, and otherwise they are parallel. None of the six A_j lies in E, and they are all distinct by the degree of a. A triple from both phases therefore always spans: two of its points determine their phase line, and the third lies on the other line but not on the first. The only dependent triples are the two monochromatic phase triples. Multiplying the original row by a common nonzero scalar merely rescales its conjugate rows, so this is also the rank rule before normalization.

## Exact all-erasure criterion and prices for distinct copies

For a kept bank of n distinct labels with phase loads n_even,n_odd, recovery after any t erasures holds iff
```
n − max(2, n_even, n_odd) >= t+1
```
for n>=2. Indeed every subset of size at most two fails to span, and all larger nonspanning subsets are monochromatic. The largest nonspanning subset has exactly the displayed maximum size. The minimum counts for t=0,1,2 are respectively 3,4,6: use a mixed triple, a 2+2 bank, or all six. No bank handles three erasures. For arbitrary nonnegative prices and a restricted bank, choose a candidate count in each phase satisfying this inequality and buy the cheapest available copies in that phase. For t=1, the two cheapest available reads from each phase are optimal; if a phase has fewer than two available no bank can meet that budget. This rule is for distinct exponents, not repeating observations.

By contrast, the row (1,a,a²) in the *same* degree-six field has six distinct affine points on a parabola, and each triple is independent by the Vandermonde determinant. Its minimum counts are 3,4,5. Thus the ambient degree, actual period, prime-field rank, and number of distinct projective phases alone do not determine the two-erasure budget. The E-rank in this comparison is different, as it must be for the stated two-line criterion.

## Reproducible binary example and source boundary

Over F₂ use L=F₂[a]/(a⁶+a+1), with polynomial residues encoded as bit masks. Taking b=a³+a² gives u=59 and v=58 in that encoding, inside F₄. The six coordinate pairs are (2,12), (4,19), (16,9), (12,2), (19,4), (9,16). Thus the bad triples are exactly {0,2,4} and {1,3,5}; for the parabola there are none. An independent finite check computed all 20 triples in both cases and tested all 64 banks. The argument over an arbitrary p uses only the two carrier lines and applies even when one phase has no fixed-field point available among the reads.

The [released elimination descent](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M63074.lean#L99-L120) keeps one fixed source input while taking coefficientwise descents. The above tests how many orbit rows would be needed **if** a nominated packet has the quadratic relation; it does not assert that this packet comes from the source, or give a common bounded pivot across primes. Compare [saturated full-phase descent](https://github.com/eliottcassidy2000/math/blob/70933099acb1ad4cb7ac203e65cc8cb405fe84ac/research/project11_saturated_frobenius_phases_exact_descent_and_read_budget.md): saturation there controls finding any fixed row with incomplete phase windows; the present rank-three example is unsaturated and counts erasures for recovering the whole prime-field descent space.

The [complete binary degree-six census](https://github.com/eliottcassidy2000/math/blob/8e2cc7e7fc95aaad06ce484ade90a878f0851a2b/research/project11_degree_six_rank_three_binary_frobenius_complete_census.md) classifies the other rank-three packets, including period-three scaled subfield witnesses.
