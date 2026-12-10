# Three tournament probes turn the mask cube into a balanced triangle

December 10, 2026. The [square range for two binary masks](tournament_square_mask_circulation_exact_range_regular_tournaments_20261210.md) bounds each scalar by \(\lfloor n^2/8\rfloor\). Three masks cannot all come close to that bound at once. The cube gives two exact joint extremal laws.

Let \(K\) range over sign matrices of regular tournaments of odd order \(n\), let \(u,v,w\) be binary masks, and write
\[
 Z=(v^{\mathsf T}Kw,\ w^{\mathsf T}Ku,\ u^{\mathsf T}Kv),\qquad m=\lfloor n/3\rfloor .
\]
Then
\[
 \boxed{
 \max\|Z\|_1=\lfloor n^2/3\rfloor,\qquad
 \max\min_i|Z_i|=\frac{m(n-m)}{2}.
 }
\]
Both bounds are attained by the same board and mask construction for every odd \(n\).

## The four antipodal rays

Center each mask by \(1/2\); it does not change a comparison because \(K\mathbf1=0\). The three values at a vertex now form a cube corner. A comparison between two vertices with vectors \(x,y\) contributes \(K_{xy}(x\times y)\) to the joint readout (in any fixed ordering of the pair). By complementing any mask we can negate two output coordinates, and taking the converse negates all three. Thus any orthant can be moved to the nonnegative orthant for upper bounds on absolute values.

Represent the antipodal ray directions by
\[
 r_0=(1,1,1)/2,\quad r_1=(-1,1,1)/2,\quad
 r_2=(1,-1,1)/2,\quad r_3=(1,1,-1)/2 .
\]
The \(r_0\) ray gives **zero total coordinate sum** in every comparison, because the sum takes the dot product with the direction of \(r_0\). The other three rays satisfy
\[
 r_1\times r_2=(1,1,0)/2,\quad
 r_2\times r_3=(0,1,1)/2,\quad
 r_3\times r_1=(1,0,1)/2 .
\]
Multiplying a ray representative by its antipodal sign negates the entire cross product, not just one entry. Hence each comparison across these three rays contributes at most \(1\) to the coordinate sum. If their populations are \(a,b,c\), that sum is at most \(ab+bc+ca\le\lfloor(a+b+c)^2/3\rfloor\), proving the first upper bound.

If the axial ray \(r_0\) is absent, the componentwise upper values are \((ab+ca,ab+bc,bc+ca)/2\). For the smallest of \(a,b,c\), say \(a\), their minimum is at most \(a(n-a)/2\le m(n-m)/2\). If even one vertex uses the axial ray, the sum bound instead gives minimum at most \((n-1)^2/9\). This is no larger than \(m(n-m)/2\) for odd \(n\ge3\), by writing \(n=3m,3m+1,\) or \(3m+2\). This proves the second upper bound; \(n=1\) is trivial.

## How antipodal signs pay the regularity budget

Use only the three active rays, with populations \(a,b,c\) as equal as possible. For each vertex choose its antipodal sign \(\sigma=\pm1\), and let \(D_A,D_B,D_C\) be the excess of plus vertices over minus vertices in the three groups. On the reference quotient \(A\to B\to C\to A\), orient a seam comparison forward iff its two antipodal signs agree. Every comparison then contributes the positive cross product shown above, so all three componentwise upper values are attained.

A vertex of sign \(\sigma\) in \(A\) has **external skew row sum** \(\sigma(D_B-D_C)\); cyclically for the other two groups. When \(n\equiv3\bmod6\), the equal groups are all odd, so give each excess \(1\) and make each internal tournament regular. In the other odd residue classes the nearest-balanced populations consist of one odd and two even numbers. Give the odd group excess \(1\) and each even group excess \(0\). The odd group is externally balanced and can be internally regular. In each even group half the vertices have external skew sum \(1\) and half \(-1\); give them opposite internal skews using a near-regular tournament obtained by deleting a vertex from a regular one. All resulting vertices are exactly balanced.

The three seam weights thus yield the advertised extrema simultaneously. For example at \(n=11\) the balanced size pattern \(3,4,4\) gives joint values \(12,14,14\) up to permutation. Each one alone can be \(15\), but the maximum of their minimum is \(12\), not even the integer \(13\) suggested by the sum bound alone. The difference is the cube's antipodal constraint, not a limitation of any particular query algorithm.
