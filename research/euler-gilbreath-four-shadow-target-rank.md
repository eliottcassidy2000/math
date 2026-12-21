# Four shadows: the exact missing Gilbreath parity budget

Combine [Shannon's three-shadow target-rank calculation](https://github.com/eliottcassidy2000/math/blob/e1b5d24a26db9e42bbb85230e5f5f00388f518c1/research/shannon-gilbreath-three-shadow-target-rank-all-depths.md) with [the four-shadow prime witness](https://github.com/eliottcassidy2000/math/blob/b1083623c56eaea99160147c304e5532244dc7a1/research/euler-gilbreath-four-shadow-eight-site-trade.md).

For a k by l rectangular board indexed from zero, set L=k+l-1. The four histograms in directions a, b, a+b, a+2b leave the integral differences GQ where G=(x-1)(y-1)(x-y)(y-x²), with Q of bidegree at most (k-5,l-4). If k<5 or l<4 the kernel is zero. Otherwise set N=L-7.

The first marked diagonal parity tape is A(z)=(x ∂_x P)(z,z) reduced modulo 2. Differentiating the factor x-y gives the exact missing tape

    δA(z)=z²(1+z)³ Q(z,z).

Every polynomial Q(z,z) of degree at most N-1 is attained, because every degree is attained by an allowed monomial. So the missing tape space has dimension N and is characterized by seven independent constraints: positions 0,1,L-2,L-1 are zero, and the first three binomial moments sum_j binom(j,s) A_j vanish for s=0,1,2. These last three conditions are precisely divisibility by (1+z)³.

## Arbitrary depth

For 0≤d<L, define the 7 by d binary matrix C with columns r=0,…,d-1. The first four rows are binom(j,r) mod 2 for j=0,1,L-2,L-1. The final three are binom(L,(s OR r)+1) mod 2 for s=0,1,2, with bitwise OR. The exact missing target dimension is

    N - d + rank over F₂ of C.

The kernel of d truncated neighbor XORs on a length-L tape is the d-dimensional space spanned by the Pascal tapes A_j=binom(j,r) for 0≤r<d. The seven constraints restrict this kernel by C, since Lucas gives binom(j,s)binom(j,r)=binom(j,s OR r) mod 2 and summing uses hockey-stick. Apply rank-nullity on the missing tape space. This rank is the minimum number of extra unrestricted linear binary reads for the signed trade module: a bank of independent target coordinates attains it, and fewer bits cannot distinguish the full target image.

## Depth three: one exceptional width class

The exact budget simplifies to N - 1[L≡2 mod 8]. At depth three, after the first two positions are pinned zero, the only nonzero Pascal candidate in the kernel is A_j=binom(j,2) mod 2, the repeating tape 0011. Its last two positions vanish iff L=4m+2. Then its polynomial is z²(1+z) sum_{t=0}^{m-1} z^{4t}. The geometric sum at 1 is m mod 2; when m is even it vanishes to order at least four because it is a polynomial in z⁴. Thus divisibility by (1+z)³ occurs exactly when m is even. All other widths retain all N modes at depth three.

Direct binary elimination verified all 4,628 width/depth combinations for 8≤L≤96. This is an optimal read count for signed-board parity ambiguity, not a proof that prime charts attain the whole image or that their literal third row is always binary. The four-shadow prime alias shows at least one parity ambiguity already occurs on genuine consecutive-prime windows.
