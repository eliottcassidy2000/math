# The mesoscopic cap crossover for the shortest critical carry word

Keep the model of the [varying-cap cubic law](https://github.com/eliottcassidy2000/math/blob/616261d57b8fa19916bbd9eb4d861da146b889d1/research/principia-marked-carry-length-varying-cap-leading-law.md): r vanishing digit marks, fixed reverse carry y_0=b=17^r, final carry zero, integer cap D=17b+E on e_j=81y_j-64y_(j+1). Put k=81/64 and S=log_k(b/E).

**Proved.** If E>=65 and E/b tends to zero (equivalently S tends to infinity), then
`L_E(r) ~ (4/pi^2) r^2 S`.
There is no requirement that S/r has a positive limit. For instance E=floor(17^r/r^A) with fixed A>0 gives the leading length `[4A/(pi^2 log k)] r^2 log r`; if E is of order b exp(-sqrt(r)), the length has order r^(5/2). If instead E/b stays between fixed positive constants, then `L_E(r)=Theta(r^2)`. These are fixed-boundary unrestricted signed-word results, not pinned-phase witnesses. When E=o(b) the only possible nonzero boundary magnitudes are b, as in the varying-cap law.

## Lower bound: an endpoint test when the ramp is shorter than r

Write Y=D/17. The varying-cap argument gives |y_j|<=Y and
`0<=Y-y_j<=(E/17) k^j`,
`0<=D-e_j<=81(E/17)k^j`.
Consequently the sum of digit deficits through floor(S) is O(b), with absolute constants; also y_j>=0 for j<=floor(S).

First obtain L/r^2 tending to infinity whenever S tends to infinity without assuming a cubic lower bound. Take m=floor((r+1)/2) and the polynomial
`Q(x)=[sin(m theta/2)/(m sin(theta/2))]^4`, with x=(1-cos theta)/2. The squared sine quotient is a normalized Fejer polynomial of degree m-1 in cos theta, so Q has degree 2m-2<r. More importantly Q is the square of a real polynomial and hence nonnegative also at exterior real positions. At x=0 it is one; on 0<x<=1 it is bounded by (m^2 x)^(-2). Exact carry moments require
`sum_j y_j Q(j/L) = -(64b/81) sum_(n>=1) k^(-(n-1)) Q(-n/L) <= 0`.
With J=floor(S), all terms up to J are nonnegative and y_0 contributes b. The rest have total negative magnitude at most
`Y (L/m^2)^2 sum_(j>J) j^(-2) <= Y (L/m^2)^2/J`.
The cap assumption gives b/Y bounded below, so L/r^2 is bounded below by a positive multiple of sqrt(J), as required. Independently, taking only y_0 and bounding every other site in the same way gives L/r^2 bounded below by a positive constant whenever E/b is bounded.

Now use the [first-root half-mass test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) with x_1=(1-cos(pi/(r+1)))/2. Its sup and variation are bounded. Its sampled signed prefix at the cutoff equals half the total absolute mass up to O(1); extending it by any fixed K sites gains at least cK-O(1) as L/r² tends to infinity, because the removable value at the cutoff stays bounded away from zero and the normalized displacement of those K sites is o(r^-2). If those sites still precede floor(S), then the O(b) cap deficit changes the weighted prefix budget by only O(1) after dividing by D, and cannot offset a sufficiently large fixed K. Thus (L-1)x_1>=S-O(1). This yields the claimed liminf on scale r²S.

## Upper bound: choose smoothing width for the actual ramp

For S tending to infinity, keep the greedy integer ramp up to its first zero at s<=S+O(1). Its total deficit from b is O(b), exactly as in the varying-cap note: until clamping the deficit grows at least geometrically, and never reaches b on the occupied sites. For any fixed C>4/pi² take N=ceil(C r² S). For a small fixed dilation width eta we have s/N<=(1-eta)x_1 eventually. The [strict-profile proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) gives a fixed margin delta(eta) for every polynomial moment-test direction against the continuum box.

Here are the transfer estimates on the new, possibly subcubic grid. Normalize the test by integral_0^1 |p|=1. The cited Legendre/Fejer estimates give sup |p| and Var(p) both O(r²). Thus the ramp replacement by b and quadrature each cost O(br²), and the exterior geometric functional also costs O(br²) by Chebyshev extrapolation and geometric decay. Relative to bN this is O(1/S). Use a w=ceil(sqrt(S))-site moving average on the controls before solving, not sqrt(r). Its adjoint displacement costs at most O(w r²), by telescoping the differences over all grid sites and paying for the O(w) removed endpoint sites. Relative to N this is O(w/S)=o(1). These relative errors fit inside the fixed continuum margin; the ramp support excludes the final zero, as before. Each real tail edge then costs at most (1-delta/2)b(17+128/w) including joins, below the cap with O(b) room at large r. The existing exact quotient roundoff gives O(2^r)=o(b) digit perturbations and preserves both the support and the integral Hasse jet. This yields limsup L/(r²S)<=C for every C>4/pi².

## Bounded-ramp window

If E/b stays bounded above and below by positive constants, the greedy ramp length s is bounded. Use a fixed moving-average width w>=256 and controls bounded by b/2, with an output grid obtained from an input interval of length M=ceil(A r²); A is a sufficiently large constant depending on the bound for s. For a degree-<r test p let Q be its box-averaged adjoint. Chebyshev extrapolation onto the w-wide enlargement and Markov give sup |p-Q|<=O(w/A) sup|p| on the input interval, so sup|Q|>=sup|p|/2 if A is large. The Legendre kernel gives integral |Q|>= (M/r²) sup|Q|. The same rescaled L1 derivative inequality used in the strict-profile proof gives a grid-vs-integral error at most O(r²/M) integral |Q|, including endpoints, so the box support is at least b A sup|p|/8 for A large. The entire ramp plus geometric exterior demand is O(b sup|p|) uniformly for A>=1: the ramp is bounded in length and the exterior factor exp(2 sqrt((s+1+n)/A)) is dominated by the geometric decay. Thus increasing A makes the support inequality strict. The real edge cap and exact quotient rounding hold as in the smoothed proof, now with fixed w and control radius b/2. This supplies O(r²), matching the endpoint order bound above. The sharp coefficient within this bounded-ramp window is not identified.
