# Overlapping pentagon frames and a rooted Petersen obstruction to a Gewirtz palette

This extends [the independent pentagon-frame proof](../moore_golden_pentagon_gluing_20261204/README.md). The claims about degree 57 below are necessary conditions, not constructions or an exclusion of the graph. The second section concerns one explicitly specified model at one root and does not assume that every Moore graph must use that model.

## Recover the triangle return from two anonymous frames

At a root of a diameter-two Moore graph, take three neighbor branches X,Y,Z. Between every two leaf branches is a matching: every leaf has a unique neighbor in the other branch, by the triangle/square conditions and distance two from its branch head. Label Y and Z by their matches with X, and write P for the matrix with P_ab=1 when Y_a matches Z_b. Then for y_a=e_Xa−e_Ya, z_b=e_Xb−e_Zb,
    <y_a,z_b>=I_ab,    <y_a,A z_b>=(P−2I)_ab.
The positive nonprincipal eigenvalue is r and the negative one is −r−1; r=1,2,7 in degrees 3,7,57. Their projectors on coordinate-sum-zero vectors are (A+(r+1)I)/(2r+1) and (rI−A)/(2r+1). In either space each separate frame consists of mutually orthogonal equal-norm vectors: the raw geometric difference vectors within one matching have squared norm 2 and Rayleigh numerator −2. Normalize them to unit length. The two cross-Grams are
    ((r−1)I+P)/(2r),     ((r+2)I−P)/(2(r+1)).
At degree 57 these are (6I+P)/14 and (9I−P)/16. No enumeration or assumed graph automorphism is used in this formula.

For P eigenphase θ, the negative-frame squared singular value is ((r+2)²+1−2(r+2)cos θ)/(4(r+1)²). Recover cos θ with multiplicity even if the individual labels are not known. Chebyshev polynomials give every trace tr(P^k), and Möbius inversion of tr(P^k)=Σ_(j|k) j c_j gives every cycle multiplicity c_j. In degree 57 the values 1/2 and 5/8 count cycles and even cycles via singular-value multiplicity at the two ends. A cycle length divisible by 5 produces a genuine local golden Fourier mode from −(P+P^−1), since order-five phases have this quadratic relation. Length 21 gives the 63-cycle by interleaving the three matching legs. Neither length is forced by this computation.

An order-2 orbit yields a rooted induced Petersen, using the root, all three branch heads and both leaves in each branch. Conversely a Petersen containing the root has such a return. Direct replay of all root/triple choices gives ten single 2-returns for Petersen and 1,750 returns of type (2,2,2) for Hoffman–Singleton. Dividing the 2-cycle tally by ten roots gives 1 and 525 Petersen copies, respectively. Controls: Petersen vertices are disjoint 2-subsets of a 5-set; Hoffman–Singleton is the two groups P(h,i),Q(j,k) over F5 with internal differences ±1,±2 and cross condition k=hj+i.

## Trace forces a Petersen at every branch pair in a Gewirtz palette

Fix one root and suppose all its matching transports are in the natural 56-hyperoval action of the Gewirtz group, allowing both collineations and correlations. For a fixed branch pair, normalize the direct matching to the identity. It and the other 55 two-matching routes are sharply transitive: a distinct source and target label are two nonadjacent leaves with one common neighbor, which must be in one of the other branches. Thus the indirect routes are pairwise disjoint as permutation graphs and each is a derangement. Their operator sum, including identity, is the all-ones matrix.

Write e_p for the indicator that a hyperoval contains a specified point, f_l for the indicator that it avoids a specified line. The 21 e_p have Gram 12I+4J and are independent. Their zero-sum span W has dimension 20. Collineations act as the usual point permutations on W. Each correlation carries e_p to f_(g(p)), and
    f_l=1−(1/2)Σ_(p∈l)e_p.
Therefore its trace on W is (5−a)/2, where a counts absolute points, those p on their own image line. For a collineation the trace is the number of fixed projective points minus one.

Let n count correlations among these 56 routes. A direct mod-3 incidence check gives n≡1 mod 3, without any orbit-type classification. For a fixed p, <e_p,g e_p> is 16 or 4 for a collineation, and 0 or 6 for a correlation. The latter values follow because a point on its image line cannot occur in a hyperoval avoiding that line; if the point is off the line, each of the five points on the line lies in four hyperovals with it, and an intersecting hyperoval meets the line twice. The sharply transitive sum of the inner products is 16². Hence the number of collineations is 1 mod 3 and so is n. In particular the collineation-only case is impossible.

Here is the independently replayed derangement table (exponents denote repeated cycle lengths). The geometry column is fixed projective points for collineations and absolute points for correlations.
    type   cycle lengths          count   geometry    trace W
     C     2^4 4^12                2520       1           0
     C     2^2 4 8^6               5040       1           0
     C     7^8                     5760       0          −1
     C     7^2 14^3                5760       0          −1
     D     2 3^2 6^8               6720       5           0
     D     2^28                     280       9          −2
     D     2^2 4 8^6               2520       9          −2
     D     2 6^9                   2240       9          −2
     D     4^2 8^6                10080       5           0
Every route with no 2-cycle therefore has trace −1 if it is a collineation and 0 if it is a correlation. If no return for this branch pair had a 2-cycle, the trace of the sharply transitive sum on W would be 20−(55−n). It must be zero, forcing n=35, which contradicts n≡1 mod 3. **Every branch pair in the palette forces a rooted Petersen.** Equivalently if a counts nonidentity collineations of trace zero and b counts correlations of trace −2, then n+a−2b=35 and a+b≡1 mod 3. A rooted Petersen accounts for three branch pairs, so the number containing the fixed root is at least 1596/3=532. If every root used this palette, then the total would be at least 3250·532/10=172900. A single root does not imply this global bound.

Independently replay the table by generating the 21 normalized nonzero triples over F4 in lexicographic order, with lines from the dot-product polarity. Enumerate six-point sets meeting every line at most twice (168). From the first such set, all elementary transvections with parameter 1 or α (α²+α+1=0) give its orbit of 56. On the point and line labels extend each generator by the inverse transpose, add Frobenius squaring, and add polarity taking a hyperoval to its six exterior lines. Traverse the permutation group generated on the 56 hyperovals, retaining the 42 point/line action and type: exactly 80640 elements. Count cycle lengths and fixed or absolute points after discarding each permutation with a fixed hyperoval. The table also excludes 5-, 9-, and 21-cycles in this model, independently of the trace test. [Gewirtz projective model](https://aeb.win.tue.nl/graphs/Sims-Gewirtz.html) · [Status of degree 57](https://arxiv.org/abs/2606.29183).
