# One cubic mixed minor can hide through a fully named valuation matrix

Combine [Weil's two cubic perturbations](https://github.com/eliottcassidy2000/math/blob/f17ee6482186d6e2dacd10ca3fc9c2385be378b5/research/weil-cubic-marked-gluing-identical-first-smith-different-middle.md) and [the single costly-reset method](https://github.com/eliottcassidy2000/math/blob/70fb281898c0698628e9538c67a4c3d16ec707a5/research/collatz-refine-only-one-reset-sharp-7433.md). Instead of changing which terms are small, leave **every** entry valuation fixed and vary only one signed cancellation. This is a local interpolation theorem, not a claim about global descent.

Take a prime p≡1 mod 3, t>r>=1, A=p^t and P=T³−A³. Set b=p^(2t+r), c=2A³ and a=p^(t+2r)(1+p^d)/2, for d>=0 or d=∞ (interpret p^∞=0). Let Q=P+aT²+bT+c. Normalized by T=AX, the right polynomial reduces to X³+1, whereas the left reduces to X³−1; each has three simple rational residue roots and they are disjoint. Lift in the six named residue classes. All fifteen edge valuations are t. All multiplication matrices have the same entry valuations, since in the basis (1,T,T²) the matrix is

    [[c,aA³,bA³],
     [b,c,aA³],
     [a,b,c]].

The determinant valuation is 9t by the cross-edge product. The first divisor valuation is t+2r, since r<t. Order two has exactly one potentially lower minor, from the last two rows and first two columns:

    b²−ac = −p^(4t+2r+d).

For the other minors the smallest valuation is 5t+r. To check this, both copies of bc−a²A³ have precisely that valuation (the second term has valuation 5t+4r). The remaining six minors are copies of c²−abA³, A³(ac−b²), or A³(a²A³−bc); their valuations are at least 5t+r. Thus with s=min(d,t−r) the Smith exponents are exactly

    (t+2r, 3t+s, 5t−2r−s).

At p=7,t=3,r=1 the Smith types (5,9,13), (5,10,12), (5,11,11) share every matrix-entry valuation, every root-pair valuation, determinant valuation 27, and five digits of each labelled address. Directly expanding all nine minors gives their minimum valuations 14,15,16.

## Stop reading when the single possible cancellation is resolved

For N>=t+2r read the six marked addresses modulo p^N. After scaling, the right root addresses at precision N−t are equivalent to their monic polynomial at that precision: one direction is expansion, and the other is unique lift of its three simple residue roots. The only changing coefficient is a/A, so this read sees p^d modulo p^(N−t−2r), while every other normalized coefficient is fixed. If a nonzero digit appears before that depth, it fixes the Smith type. Otherwise d>=N−t−2r. Consequently the largest hidden variation in the largest exponent is exactly max(0,2t+r−N); choose the first unread depth and the saturated depth to attain it. Retaining additional independent comparisons cannot repair a missing signed minor digit.

The distinction from the affine-remainder family is material. The earlier two-small-shifts law gave two equal first Smith exponents. Here even the full matrix-entry valuation board, which exposes the smaller first exponent, leaves the other two exponents variable until the critical signed cancellation is read.
