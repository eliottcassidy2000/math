# Same tournament valuations, different integral polynomial gluing

Here is an exact finite interpolation test for the absolute-shtuka reconstruction. It is not an identification with the Lean definition. The source anchor is [Project Zeros M12300](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M12300.lean): w771558 rewrites on pointwise equality on the same marked set, w144377 enlarges by *zero*-valued marks, and w314239 and w878228 use the same embedded F_p marks under Frobenius. The tests below supply a concrete reason to keep actual transition data in a separate integral interpolation model. In particular, reducing all labels and then choosing independent lifts is not a substitute for transporting one marked chart.

## The overlap module

Let R be a DVR of uniformizer pi. Let A and B be disjoint finite sets of elements of R, P=prod(T-a), Q=prod(T-b), and S=R[T]. The integral gluing sequence is

    0 → S/(PQ) → S/(P) ⊕ S/(Q) → S/(P,Q) → 0.

The last map is the signed difference of residue classes. The kernel is the fiber product: if f-g=uP+vQ then f-uP=g+vQ. The first arrow is injective since (P)∩(Q)=(PQ): prove the equality over the fraction field using distinct roots, then use monic division over R. The two side values therefore arise from one integral polynomial exactly when their classes agree in C=S/(P,Q). For interpolation this gives a polynomial of degree <deg P+deg Q, unique among such polynomials. This does not assert a bound on archimedean coefficient height.

In S/(P), C is the cokernel of multiplication by Q. Its determinant over the fraction field is prod_a Q(a), so its length is exactly sum_(a,b) v(a-b). But the *largest Smith exponent*, not that sum, is the least d such that multiplication by pi^d makes **every** pair glue. Its individual Smith exponents count the independent failure coordinates. If A,B are stable under an unramified coefficient Frobenius, the sequence and integral gluing test commute with that semilinear action: it fixes the monic P,Q and permutes each marked row across its own chart. This local statement neither supplies cross-prime descent nor asserts that arbitrary lifts are Frobenius-stable.

## Four marked sites: even all six edge valuations miss the answer

At p=2 fix A=(0,4), and take B=(8,12) or (8,28), in the displayed order. Both ordered four-vertex charts agree entry by entry modulo 16. Both give the *same labelled six-arc valuation array*: inside A and B the valuation is 2, and cross marks in row order are (3,2,2,3). Thus even the complete valuation-labelled transitive tournament, not just a histogram, identifies these two charts.

On basis (1,T) of S/(T²−4T), multiplication by Q is respectively

    [[96, 0], [-16, 32]]  and  [[224, 0], [-32, 96]].

The determinant valuations are both 10. The least entry valuations are 4 and 5, so the exact mixed quotients are

    (Z/16) ⊕ (Z/64)   and   (Z/32) ⊕ (Z/32).

The first chart needs two more bits after precision four to guarantee gluing; the second needs only one. In particular, the same local ranks, the same full edge valuations, and the same product loss all leave the required gluing exponent ambiguous. Replacing every address by 2^r times itself preserves this example at every scale: the two exponent pairs become (4+r,6+3r) and (5+r,5+3r), by scaling the linear coefficient by 2^r and the other entries by 2^(2r). The lost bit is a cancellation in the marked linear coefficient of Q mod P. Keep the multiplication remainder on the seam rather than adding more copies of the valuation-only board.

The special fibers by themselves explain why this failure is easy to miss. The integral algebra S/(PQ) reduces to the product over residue labels a of k[T]/((T-a)^m_a). Evaluating at points in k reads only the constant of each local factor. The other m_a−1 coordinates are jets, recoverable from the integral algebra but absent from the residue-only read. Even that special fiber with its full jet algebra agrees for the two four-site examples; the mixed overlap over the DVR is a stricter test.
