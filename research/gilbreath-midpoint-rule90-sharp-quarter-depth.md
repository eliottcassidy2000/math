# The midpoint Rule-90 lift has a sharp first-quarter gate depth

Work in the frozen signed triangular transport of [Euler's midpoint theorem](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md), at dyadic width P=2H. Write u for gate height above the source row, i for the horizontal coordinate, and make only (H,0) negative in the reference. For P>=16 the full even interior quotient first becomes attainable at **height P/4**. At P=8 its first height is 3. Moreover at P>=16 one can generate the full quotient using only power-of-two heights up to P/4, plus the two gates (3,1),(3,2).

The prior [simultaneity theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) identifies attainable divided mod-eight responses with the span of active invisible gates; all masks below are in this span. The incoming mask is z^i(1+z)^u over F2. Put c=wt(i)+wt(u)-wt(i+u), the number of binary carries in i+u, equal to v2 binom(P-1-u,i) since P-1-u is the binary complement of u. Invisible means c>=1. Activation equals [c=1] XOR [u<H and i is a submask of H-u].

## Why the first quarter is necessary

Consider each high-half Hamming slice S_w={H+j:0<=j<=H-2, wt(j)=w}, for 1<=w<=log2(H)-1. Every active response of height u<H/2 is even on each S_w.

* A gate entirely in the low half gives zero. A gate starting in the high half is in the positive reference; its even-per-Hamming-slice property follows by applying the [positive slice theorem](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) at width H to the translated index i-H. Both the carry count and incoming stencil are unchanged by translation.
* For a gate crossing the midpoint, i<H<=i+u, the carry across H is preceded by at least one carry, since u<H/2. The positive activation is therefore zero. The midpoint flip requires i to be a submask of H-u and hence i<=H-u, while crossing requires i>=H-u. At equality only the last source H belongs to the high half, and it lies in S_0.

These slice tests are independent on the even interior space: pair a fixed low source with a representative of each S_w. Thus shallow probes miss at least log2(P)-2 independent bits, not just one total parity.

## Why the first quarter suffices

For u=2^k every active mask is a pair {i,i+u}. It occurs precisely when bit k of i is 1 and ([bit k+1 of i is 0] XOR [i<H and 2^k divides i]). The resulting graph using u=1,2,...,P/4 in **powers of two** has isolated points 1 and 2 and one component on all other interior sources.

At P=8 the pairs {3,4},{3,5},{5,6} prove the claim. For P>=16 the even-index graph contains the doubled graph at width H, so positions 6,8,...,P-4 are connected. Among odd indices the edges at u>=2 exchange adjacent unequal bits above the least significant bit. All such swaps are allowed (the midpoint flip is off on odd i), so the odd indices of each given Hamming weight form a connected component before the u=1 links. For weight w=2,...,log2(P)-2, choose odd i=H+1+4t with wt(t)=w-2 and 0<=t<H/4. Its u=1 edge joins the connected even set. The maximal odd weight log2(P)-1 joins via i=H-1. Point 4 joins via i=3 and P-2 via i=P-3. The activation formula gives no pairs incident to 1 or 2.

Finally (3,2) is active with mask {2,3,4,5} (one carry, no flip), and (3,1) is active with mask {1,2,3,4} (two carries, a flip). Add these in order; each supplies one missing independent interior direction. At P=8 heights 1 and 2 give the three pair edges listed above, so height 3 is required and sufficient.

This is an exact gate-depth budget, not a bound on prime-gap size, not a count of bit reads, and not a realization of the signed reference by primes.
