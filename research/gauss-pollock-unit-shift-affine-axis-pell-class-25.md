# An exact unit-shift Pell family in the formerly blocked class 25

[Shannon’s obstruction](https://github.com/eliottcassidy2000/math/commit/dcf699ba838c93f4513180e6a5a2b641ff3351cd) forbids a bounded denominator for the homogeneous axis ratio after shifting the singleton by 1. Use [Paley's root-52 witness](https://github.com/eliottcassidy2000/math/commit/a1beb03fe6271399c858ad01f751d170236c3065) to find an affine rather than homogeneous axis. This produces infinitely many exact positive distinct sums for roots m≡25 mod 27 with fifth shifted index m+1 and total shifted-index sum 5m. It does not cover all roots of that class.

Let F(n)=(n³−n)/6. With a=4m−1, take Hadamard coordinates U=m+1, V=(D+2)/2, W=(D−2)/2 for the quartet, and the singleton m+1. Equivalently, the five indices are
`(5m+D)/4, (5m−D)/4, 3m/4, 3m/4−1, m+1.`
They have sum 5m. Expanding the cubes, or inserting U=(a+5)/4 and V−W=2 into the exact shifted FCC equation, yields
`sum F(index)=m³  iff  15D²=8m²−42m−8.`
The constant difference 2 is chosen from the root-52 packet: its signed axes can be taken as (53,19,17). In a+U the binomial 5(a+1)/4 cancels the same a+1 factor in the residual cubic. That is why fixing the affine ratio (U−1)/m=1 is useful even though fixing U/a is impossible.

Set X=8m−21. The conic becomes X²−120D²=505. Start at (X,D)=(395,36). Iterate the twelfth power of (X,D)→(11X+120D,X+11D); the matrix has determinant one and preserves the norm. Modulo 864 its twelfth power is [[1,576],[228,1]]. Since 3|D remains true, X stays 395 mod 864; since 4|D remains true, the indices are integral. Thus all steps satisfy m≡52 mod108 and hence m≡25 mod27. The coordinates increase. For m≥52 the conic gives 0<D<m−4, so
`3m/4−1 < 3m/4 < m+1 < (5m−D)/4 < (5m+D)/4.`
All five shifted indices are at least 2, distinct and positive. The initial indices are 38,39,53,56,74 as expected.

Indeed U/a=(m+1)/(4m−1) and gcd(m+1,4m−1)=gcd(m+1,5)≤5, so the denominator grows linearly. This family satisfies rather than evades the growing-denominator obstruction; it replaces the frozen homogeneous ratio by an affine one. Since m≡25 mod27, the zero shift remains locally blocked throughout.
