# Reciprocal binary edge addresses lift, but leave no room for a second large row

The [additive address obstruction](https://github.com/eliottcassidy2000/math/commit/62ad8693ff075c87f6666baf332a8b9e1f9ed8cd) motivates trying a nonlinear relabelling of the edge difference. In inverse addresses there is a sharp role reversal: the small rows lift in every binary rank, but their projections exclude every additional large row.

Put F=F_(2^e), q=|F|, e>=2. Choose one large quotient row as the vertical Y in X⊕Y with X=F and dim Y=e. The projected small rows, indexed by i∈F, are graphs of F2-linear maps A_i:X→Y. Suppose the mutual intersection of graphs i,j has the unique nonzero input
```
x_ij=c/(i+j),        c∈F* fixed.
```
No bilinearity in i and no multiplication chart for the large rows is assumed. Then necessarily
```
A_i(x)=A_0(x)+L(i x),     L:F→Y linear, ker L=F2 c.
```
Conversely every such family has the required intersections. All its physical height lifts are
```
h_i(x)=Tr((d+b i)x),     Tr(bc)=1,
```
with d arbitrary. There are exactly q²/2 lifts; all are equivalent by changing the splitting off the seam. But no second large quotient row can be disjoint from the small projections.

## Rigidity of the coordinate functions

A scalar function f:F→F for which
```
Tr(c (f(i)+f(j))/(i+j)) = 0         (i≠j)
```
has all its graph slopes in a hyperplane, thus at most q/2 directions. [Ball's finite-field directions theorem, Theorem 1.1](https://web.mat.upc.edu/simeon.michael.ball/hassedirection.pdf), implies f−f(0) is F2-linear. Indeed the cases with direction divisibility 1 or 2 both give strictly more than q/2 directions, and in the remaining cases the graph is subfield-linear or a line. This step is what allows f to be completely arbitrary before the test.

Write f(i)−f(0)=Σ_(k=0)^(e−1) a_k i^(2^k). Taking j=0, the trace function of c times this polynomial divided by i vanishes on F*. For k>=1 the exponent 2^k−1 is a circular binary word of weight k with one contiguous run of ones. Its doubling orbit modulo q−1 has length e (there is just one rise), and the orbits for different k are disjoint by weight. Hence the trace expansion has no inter-term coefficient cancellations on these nonconstant orbits. The polynomial of degree at most q−2 representing that trace on F* is identically zero, so every a_k for k>=1 is zero and Tr(c a_0)=0. Therefore f(i)=d+b i with Tr(cb)=0, and every such function works.

For each covector η of Y, represent the functional x↦η(A_i x) by the trace pairing with f_η(i). At x_ij the intersection condition gives the homogeneous slope equation above. Thus f_η(i)=d_η+b_η i with Tr(c b_η)=0. Linearity in η gives a common map L with L(c)=0 and the asserted formula for A_i. Since each pair has a one-dimensional kernel of intersection, ker L is exactly F2 c. Replacing the slope condition 0 by 1 gives the height lifts: subtract any b i with Tr(bc)=1 and use the homogeneous classification. The difference between any two lifts is an ambient covector. In fact every slope difference with trace zero on c factors through L, and the constant term can be corrected by an independent covector of X.

## Why it cannot complete the register

For any x≠0, as i varies the small projected y-values form exactly the affine hyperplane A_0(x)+im L, each twice. Any other large quotient row is the graph of a linear B:X→Y since it must avoid the fixed vertical row. Disjointness from the small rows would require η(B−A_0)(x)=1 for all x≠0, where η cuts out im L. This is impossible for a linear functional in dimension at least two. Thus the inverse-address factorization is liftable in isolation, yet cannot be part of a mixed optimum, which needs 1+q/2 large rows. This says nothing about arbitrary non-additive edge address factorizations, and it is finite geometry rather than a prime bound.

## Error correction in the reciprocal chart

The legal height registers, read one covector per row, are the words i ↦ d+b i with the slope b restricted to Tr(bc)=1. This is a coset restriction of the degree-one Reed–Solomon code, with exact row distance q−1: two affine functions agree at at most one position, and two allowed slopes can be distinct for e>=2. Thus two unerased rows determine the lift, and the sharp worst-case substitution radius is floor((q−2)/2). This does not strengthen the general binary-seam decoder outside the reciprocal chart, nor does it supply the missing large rows.
