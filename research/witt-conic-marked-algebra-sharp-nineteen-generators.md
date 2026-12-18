# The independently marked Witt conic algebra needs exactly nineteen generators

Use the smooth conic Q and the three distinct marked points P1,P2,P3 in [the transported cap geometry](https://github.com/eliottcassidy2000/math/blob/9334c8930c5a6a02fd403845dcfd8b593184c789/research/witt-order75-conic-full-shared-cap-hilbert-function.md). At each point use local weights (1,2) along the conic tangent and its normal linear equation. For a homogeneous plane form F of degree m, denote its three orders by v_i(F). Let the independently marked algebra be
```
R = direct sum over (m,n1,n2,n3) of
    { F of degree m : v_i(F)≥n_i } t1^n1 t2^n2 t3^n3,
with all degrees and marks nonnegative.
```
The count here is for this marked algebra, not the unmarked ring F5[g,a,b]. It sharpens [the lines-and-conics generation theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bce3adcf26e000e8857a8a853685687f64945f4f/sources/witt-conic-independent-cap-marks-finite-generators.md).

**The sharp minimal number is 19: fifteen line generators and only four genuinely new quadratic generators.** Those four are Q with marks (2,2,2) and the three permutations of (2,2,1).

## Proof

The degree-zero part is the ground field. A nonzero line has total mark budget ≤2, counted by intersection with the conic. Degree one thus has three unmarked coordinates, three two-dimensional singly marked spaces, one tangent in each of the three doubly marked point spaces, and one chord for each of the three distinct marked pairs. This is 3+6+3+3=15. All fifteen are indecomposable. Equivalently, after restricting to the conic, they are the quadratic monomials in five formal binary degree-one generators: two unmarked coordinates and three tagged linear factors cutting out the three points.

By the chord-lift exact sequence, degree-one generators and the 27 copies Q tagged by 0≤n_i≤2 generate the algebra. Indeed first lift the restriction as products of marked lines, then divide the remainder by Q with tag min(n_i,2) in each slot, which lowers plane degree by two. Factorization over the algebraic closure suffices for the first step, by linear descent of the span.

For Q tags whose total is greater than four there is no product of two marked lines of that total, whereas Q carries up to two at every point. This forces the four stated generators. For total at most four, choose a larger tag ≤(2,2,2) having total four. Its shape is (2,2,0) or (2,1,1), up to permutation. Mark the relevant tangent T_i twice and chord C_ij once at each endpoint.
- At (2,2,0), the two products T_1 T_2 and C_12² have proportional restrictions to the conic, with the same divisor 2P1+2P2.
- At (2,1,1), T_1 C_23 and C_12 C_13 have proportional restrictions, with divisor 2P1+P2+P3.

In either case their appropriately scaled difference is a nonzero multiple of Q: the plane products are not proportional because their line factorizations differ. Erasing marks in those factorizations gives the same identity with any lower tag. Thus all 23 other quadratic copies are redundant. The argument also proves that no generators of higher plane degree are needed.

The four surviving quadratic marks have a simple interpretation: two individual lines can spend only four marked intersections in total, but a shared conic can spend six. Distinguishing three slots is what separates the three five-mark generators.
