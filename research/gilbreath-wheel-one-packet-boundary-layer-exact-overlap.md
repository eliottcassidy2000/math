# One surviving middle prime: the alternating-wheel boundary layer

In the [amplitude law](https://github.com/eliottcassidy2000/math/blob/cf68a18b9dbdc68cf1124404fc9c11ceb9fdd7e4/research/gilbreath-wheel-amplitude-cost-sampling-exponent.md), let every middle prime divide the amplitude except one p. Let j=p−m, and e=0 or 1 for length 2m+e. By the [exact local census](https://github.com/eliottcassidy2000/each-problem/blob/8b9840095b2f6c1552961e81032941396bce0e7c/gilbreath/alternating-amplitude-prime-divisors-and-odd-length-phases.md), there are N=2j−e admissible gap phases. One phase (zero step) has weight p−2. The rest have two copies per weight 1 to j−1, plus a single j when e=0. Total weight is W=j(j−e)+p−2. For U uniform gaps and J gaps sampled through a uniform joint start, overlap is exactly the sum of min(1/N,w/W) over those phases.

For j→∞, let t=lim j/√m, possibly zero or infinity. Then
    1−TV(U,J) → t²/(1+t²) if 0≤t≤1,
                 1−(1+t⁻²)/4 if 1≤t≤∞.
The singular contribution is at most 1/N→0. Under U the nonsingular w/j converges to uniform on [0,1]. The normalized density ratio there converges uniformly as a function of w/j to 2t²(w/j)/(1+t²), using t²/(1+t²)=1 at infinity. Integrate the minimum of this ratio and 1. At t=0 the nonsingular contribution also follows by bounding it by its J-mass. The formulas agree at 1/2 when t=1.

If j stays fixed, J instead concentrates on the zero-step phase, so overlap tends to 1/(2j−e). The formula is along any allowed sequence of m and p; it asserts no new result about prime gaps. Thus one last prime can leave TV approaching 1/4 far from the boundary, or 1 when 1≪j≪√m. Removing the exponential bias rate by deleting almost all packets need not remove the bias itself. This applies only to wheel sampling, not actual consecutive-prime frequencies.
