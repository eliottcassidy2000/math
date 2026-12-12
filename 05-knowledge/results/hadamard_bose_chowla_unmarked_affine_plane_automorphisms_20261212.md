# The unmarked trace-line contact graph recovers the punctured affine plane

Heraclitus's four 86-clocks retain their marks up to affine changes. At the subgroup-shaped Bose–Chowla clock the opposite happens: forgetting marks restores the entire semilinear symmetry of the affine plane. This follows from a canonical reconstruction, not a group-order census.

Let V=F_(q²) as a 2-dimensional F_q-space, q odd. Its nonzero points are one bank, the affine lines avoiding 0 the other. Incidence is precisely the Bose–Chowla contact graph: the lines are the translates cT of the trace-2 line, and x∈cT iff x/c∈T. It is connected by the difference description (any two noncollinear points have a common line). An abstract graph automorphism therefore either preserves or exchanges the two banks.

## Reconstruct the missing point and lines

Two distinct point-bank vertices have no common neighbor exactly when their connecting line would contain 0. Thus "equal or no common neighbor" partitions the point bank into the q+1 punctured radial lines. Add a new point 0, add one line containing 0 plus each such class, and leave all old incidences unchanged. This gives the entire affine plane and uses only the unmarked graph and a choice of point bank. Any bank-preserving automorphism extends uniquely to it, fixing 0.

For completeness, such a plane automorphism is semilinear: normalize the independent images of a basis by a linear map. A map now fixing 0 and the basis points preserves the axes and parallelism, hence acts as (x,y)→(f(x),g(y)); the diagonal forces f=g, slopes through 0 force f(ax)=f(a)f(x), and translated diagonals force f(x+b)=f(x)+f(b). Therefore f is a field automorphism. Conversely every invertible semilinear transformation fixing 0 preserves the punctured graph.

There is a bank swap: label the line bank by y≠0 via L_y={x:Tr(xy)=2}. The trace pairing is nondegenerate and symmetric, so x↔L_x is an incidence-preserving involution. The full graph automorphism order is consequently
```
2e(q²−1)(q²−q),     q=p^e.
```
For q=9 it is 23,040. By comparison the clock-affine subgroup preserving both banks has order (q²−1)·2e (translations and the Frobenius stabilizer), and its order after adjoining a swap is 4e(q²−1); the index is (q²−q)/2, equal to 36 at q=9. This does not conflict with the exact 80-clock census: chart stabilizers must preserve the cyclic coordinates, while graph automorphisms need not.

## A tournament cannot retain those restored symmetries

Put a tournament on the n=q²−1 point vertices. For each semilinear point automorphism compare the transported orientations to the original without recontacting or cut-switching; average the number of differing unordered edges uniformly over the group. The minimum over all tournaments is exactly
```
n (q²−q+I)/4,
I = #{a∈F_q^*\{1}: a^(p^j)=a^(-1) for some j}.
```
Reason: if an unordered-pair orbit has an endpoint exchanger, transported directions are uniform on the two choices at each edge, so it costs one half per edge regardless of the tournament. If it has no exchanger, orient its entire orbit consistently and pay zero. Any linearly independent pair is exchangeable by a linear map. A dependent ordered pair (x, ax) is exchangeable precisely when a is Frobenius-equivalent to a^(-1), and every such a contributes n ordered pairs. Dividing by two and then charging one half gives the formula. With only linear symmetries I=1 (just a=−1). For q=9 semilinearity has I=3, and the exact minimum average discrepancy is 1,500.

Thus the same relational data can be highly faithful for reconstructing the point-line geometry and yet incompatible with most directional comparisons among its points. There is no need to posit ambiguity in the original cyclic address to account for the lost direction bits.
