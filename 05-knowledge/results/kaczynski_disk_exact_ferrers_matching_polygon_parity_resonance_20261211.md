# Exact checkerboard defect for unconditional Ferrers boards, and the polygonal correction to the odd bank

2026-12-11. This continues Shannon's rim-domino step, Gauss's boundary savings, and Euler/Hadamard's smooth convex support law. The new ingredient is exact matching across the four quadrants. An odd-over-odd rational facet can change even the leading boundary coefficient; no positive-curvature estimate should be extrapolated to it.

## 1. Exact matching on a reflection-symmetric order ideal

Let S be a finite subset of Z² invariant under changing either coordinate's sign, and downward closed in (|x|,|y|). On its nearest-neighbor graph,
    
    |S|-2ν(S) = |Σ_(x,y in S) (-1)^(x+y)|.

Indeed rim-peel the strictly positive quadrant: remove the last two cells of a row longer by at least two than the next row, or remove the last cells of the last two rows in a positive equal-length run. Keep reflecting the selected domino into the other quadrants. The residual positive quadrant is a staircase of width k. If k=0, peel the four axial rays in exterior pairs. The remainder is a star, which saturates its minority color.

If k≥1 put d=k+1. Each axial ray has length at least d−1, as the triangle had width d−1. Pair off each tail beyond d, leaving that ray of length d−1, d, or d+1. Apart from omitted tips or one-site extensions the remaining graph is the diamond |x|+|y|≤d. The following matching saturates its interior color and leaves all four tips free. On the inner diamond of radius d−1, horizontally match all but one cell of each row. For each noncentral row leave its leftmost cell unmatched, and pair it with the next cell to its left on the outer shell. On the central row instead leave its rightmost cell (d−1,0) and pair it to (d−1,1) on the shell. These shell destinations are distinct, are never tips because d≥2, and all have the shell's color. All still-unmatched cells have that same color. We can now remove any omitted tips and pair each extended cell to its own free tip. The resulting matching leaves at most one color unmatched, as claimed. The proof includes empty S if the sum and matching size are both zero.

For the original board V let P be its number of boundary sites, E its outside bonds, N its size, and I its erosion by all four nearest-neighbor steps. If the boundary admits a matching to outside, the exact distance-three optimum **within matching deletion** therefore is

    B₃^del = 3N/2 + (E−P)/2 + |Δ(I)|/2,      Δ(I)=Σ_I (-1)^(x+y).

In fact deleting a matching from the full grid gives distance at least three by the topmost/bottommost occupied-row cut argument in Shannon's note. Replacing any partial outward matching by a full one only removes boundary-touching internal edges, at most one per new outward match. The full bank has 2N+E/2 reads, and maximum deletions are P+ν(I). So all the geometry entering the deleted bank beyond perimeter is a single signed interior count, exactly rather than up to a bounded seam error.

## 2. Symmetric convex polygons and affine resonance

Let K be a convex polygon with nonempty interior, invariant under both axial reflections, and V=(RK)∩Z². Use A=h_K(1,0), B=h_K(0,1), H=h_K(1,1). Its first quadrant upper profile in scaled coordinates is R f(x/R), with f nonincreasing and concave on [0,A]. Let its nonvertical affine pieces be f(t)=c_j−s_j t, on x-intervals of length ℓ_j. Denote by J the pieces with rational slope magnitude s_j=a_j/b_j in lowest terms with a_j and b_j both odd. Then as R→∞,

    B₃^del = 3N/2 + 2(A+B−H)R
             + R |Σ_(j in J) (ℓ_j/b_j)(−1)^[floor(b_j R c_j)−max(a_j,b_j)]|
             + o(R).

The remainder can be O_K(1) when all slopes are rational.

For clarity, the boundary argument also works in the affine case. Put h_x=floor(R f(x/R)); append h_(floor(AR)+1)=−1. At a column whose unfloored drop is <1, the only boundary site in that column of the first quadrant is its top; send north. From the first drop ≥1, or the final column if there is none, send every boundary site east. The images are distinct within the directions and occupy disjoint columns between directions. Reflect the rule to other quadrants and include each axial preimage once; non-axial preimages stay in their strict quadrant unless already on an axis, and axial conflicts with strict-quadrant preimages are already excluded by the inclusive first-quadrant rule and reflection. The first-quadrant count is Σ_x max(1,h_x−h_(x+1)); before the transition x+h_x is nondecreasing and after it nonincreasing, so this is 1+max_x(x+h_x)=RH+O_K(1). The axial corrections are bounded for a fixed K of nonempty interior (in particular only boundedly many columns have height zero). Thus P=4RH+O_K(1). All occupied rows/columns are intervals, so E=4(A+B)R+O(1).

In the positive quadrant of I, column x has height L_x=max(0,min(h_x−1,h_(x+1))). Except O_K(1) endpoint columns, one may restrict to nonempty columns with x and x+1 on the same profile piece. The alternating column sum is [(-1)^(x+1)+(-1)^(x+L_x)]/2. The first term sums O(1). For a rational piece s=a/b put m=floor(b R c), e=max(a,b). Then L_x=floor((m−ax−e)/b). A block of b columns has zero signed mean over two periods if a,b have opposite parity, since a shift of b changes the sign. If both are odd, let r be the residue of m−e+(b−a)x mod b. Then (-1)^(x+L_x)=(-1)^(m−e+r), and over b consecutive x each r occurs once, giving mean (-1)^(m−e)/b. For an irrational piece, in each x parity class use equidistribution mod 2 of R c−s x, or its constant shift, to get o(R). This equidistribution is uniform in the intercept since for fixed Fourier modes a geometric-series bound is uniform and interval indicators can be sandwiched by periodic continuous approximants. Reflection quadruplicates the positive-quadrant imbalance, while the axes contribute O(1). Substitution proves the formula.

Example: for the radius-r integer diamond, N=2r²+2r+1, E=8r+4, P=4r and |Δ(I)|=2r−1 for r≥1. Thus B₃^del=3N/2+3r+3/2. In contrast the axis-aligned square has no odd/odd sloping facet. Different rational facets can cancel in the signed sum *before* taking its absolute value. This is a statement about matching deletion, not the unrestricted read budget.
