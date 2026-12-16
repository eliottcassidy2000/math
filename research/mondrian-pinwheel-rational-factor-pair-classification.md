# A pinwheel seam is a factor-pair test, not just a convex optimum

The [fixed-seam rigidity proof](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md) and [fixed-piece periodicity](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) leave a genuine arithmetic eligibility test. A five-piece pinwheel gives an exact closed form. It has no full cut, and even when a real layout exists uniquely it may have no rational version at any integer scale.

## Exact classification

The register is the cyclic pinwheel in a rectangle: four exterior rectangles, in opposite pairs, wind around one central rectangle, with each exterior rectangle reaching one distinct corner. Assign opposite exterior areas \(A,A\) and \(B,B\), and interior area \(C\), all positive. Normalize the outer axes independently to unit length; divide the areas by \(T=2A+2B+C\), writing \(a,b,c\). A half-turn preserves this area-labeled seam register. By uniqueness the center is therefore centered. If its normalized width and height are \(x,y\), choose the chirality in which the two horizontal border pieces have normalized area \(a=(1+x)(1-y)/4\). The vertical pair has \(b=(1-x)(1+y)/4\), and \(c=xy\). It follows that
\[
 x=a-b+\sqrt{(a-b)^2+c},\qquad
 y=b-a+\sqrt{(a-b)^2+c}.
\]
Both are positive. If \(a\ge b\), then \(1-a+b>0\) and \((1-a+b)^2-[(a-b)^2+c]=4b>0\), so \(x<1\), and \(y\le x\). Swap \(a,b\) otherwise. These formulas therefore construct the unique real pinwheel for positive weights. Explicitly, set \(l=(1-x)/2\), \(r=(1+x)/2\), \(s=(1-y)/2\), \(t=(1+y)/2\). Its five rectangles are \([0,r]\times[t,1]\), \([l,1]\times[0,s]\), \([0,l]\times[0,t]\), \([r,1]\times[s,1]\), \([l,r]\times[s,t]\). The same test holds in any rational outer rectangle, because the separate affine normalization and its inverse are rational maps.

For integer area *ratios* \(A,B,C\), all normalized coordinates are rational iff
\[
 \Delta=(A-B)^2+CT=(A+B+C)^2-4AB
\]
is a square integer. Equivalently there are positive integers \(U,V\) with
\[
 UV=AB,\qquad U+V=A+B+C.
\]
Indeed \(U,V\) are the roots of the monic quadratic with this sum and product, and a rational root must be integral. A rational target translates exactly to a factor pair, not a genuine Boolean degree of freedom in the fixed register. Equivalently, for fixed \(A,B\), the admissible values of \(C>0\) come from factor pairs of \(AB\) with \(U>\max(A,B)\), \(V<\min(A,B)\). In the example \(A=B=2,C=1\), the pair is \(4,1\), and a \(3\times3\) square has the required integer rectangles.

## Equal-area obstruction, including modules

If the four border rectangles each have the same area as one constituent of the center and the center is made from \(m\ge1\) such constituents, the ratios are \(A=B=1,C=m\). Then \(\Delta=m(m+4)\) lies strictly between \((m+1)^2\) and \((m+2)^2\). No integer scaling of this frame, or insertion into a rational parent rectangle, can produce an integer equal-area tiling. At \(m=1\) the unique real five-piece center has normalized side \(1/\sqrt5\); balanced seams alone cannot distinguish this irrational witness from a rational one. This obstructs one natural recursive pinwheel gadget for an equal-area reduction. It neither classifies non-guillotine tilings nor asserts any complexity result for growing piece count. Opposite border rectangles in this register are congruent after the half-turn, so the rational weighted example does not itself satisfy the noncongruence clause of a perfect Mondrian partition.
