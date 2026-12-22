# Improved universal uncapped Cramér–Gilbreath lower rate: 0.42900349
2026-12-22. Combines Hardy's first two shared-bit numerical vetoes, Euclid's honest fixed-path parity register, and our lifted shifted-height cooling fence. This improves the previous universal .2938153733 lower rate, not merely a low-debt or fixed-origin sector.

Let X_i be independent geometric nonnegative raw values with ratios v_i=log i/(2+log i). F_n is the event final apex A>=2. Then
liminf_(n→∞) -(log n)/n log Pr(F_n) >= 2 u_4 = .42900349...
where u_4 is the lower solution of binary entropy H_2(u_4)=3/4.
The endpoint construction still gives limsup <=1. This is the independent model of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1), not actual prime gaps.

## 1. Numerical veto implies a block-four path bank
Fix a raw source I, with all others <=B. Write h(a,b) for the apex of its cone with a raw sites to its left and b to its right. Hardy proved h<=B at odd-odd (a,b), and h<=2B at a=b=2 mod 4. For completeness:

At odd-odd a,b, the two inward parents are |U-L| and |U-R| sharing U at (a-1,b-1); the other inputs L,R are earlier odd-odd cells at (a,b-2) and (a-2,b), or background-only cells at a=1 or b=1. By induction L,R<=B, so reverse triangle bounds the final difference by |L-R|<=B. This covers both axes using background-only cones. On the coarse even-even grid define A(i,j)=h(2i,2j). Its update from adjacent coarse parents x,y is f_C(x,y)=||x-C|-|y-C|| with C an original odd-odd cell, hence C<=B. At coarse odd-odd the two coarse parents arise from common U and earlier coarse odd-odd cells L,R<=2B. If U<=2B they remain bounded by 2B. If U>2B, for each center C<=B one has f_C(U,L)=U-[C+|L-C|] in [U-2B,U], since L<=2B. The two coarse parent values therefore differ by <=2B; the outer f_C cannot increase their difference. A parent on the coarse axis is a two-step endpoint fold against values <=B, which satisfies the same bound and interval property relative to U. This proves the second veto by induction.

Thus any actual backwards dominant path whose height exceeds 2B throughout, read outwards from its raw source, has all COMPLETE consecutive blocks of four directions constant. At even times the first veto forces each consecutive pair constant (both arms odd forbidden); then the second veto forces each consecutive pair-of-pairs constant at times divisible by four. Final incomplete block unconstrained. At length r the union over all raw starts contains at most n*2^(r/4+3) such paths. The root location is determined by its direction word; there is no extra hidden exponential factor.

## 2. Honest charge on every high block-four path
For a fixed path of length r, sibling parity at each expansion is the parity of the newly exposed raw endpoint XOR a function of already revealed raw parities. As in [Erdos's triangular register proof](https://github.com/eliottcassidy2000/math/commit/150d4493c57d47ebd8fa7f72691a6bdb3b1ece8c), the conditional bit probability differs from 1/2 by O(1/log j) at new endpoint j. Uniformly over r>=h_n with h_n=ceil(n/sqrt(log(n+2))), the accumulated deviation is o(r): discard <=sqrt n small indices and use O(1/log n) for the rest. For a fixed u<u_4, Chernoff gives
Pr(parity charge <=u r) <= exp(-r(log 2)(1-H_2(u))+o(r)).
Union bound over every named block-four path and r>=h_n still costs only exp(r log2/4+O(log n)). Thus except on an event of probability exp(-Omega(h_n))=exp(-omega(n/log n)), EVERY such path has sibling parity charge >=u r. When an actual dominant path is among these paths, the telescoping numerical height receipt gives raw ancestor >= final height of that path +u r. No claim of independence under selected-path conditioning.

## 3. Force a long high path using the shifted-row cooling fence
Write M and B for the largest and second-largest raw values of the whole tape, including multiplicities; M_r the maximum of row r. Pick a fixed lambda<delta_*=.14690768667 from the [lifted shifted-height tower bound](https://github.com/eliottcassidy2000/math/commit/9eca2c372a7e5850c37744eb3a624f7ac5e9b072), sufficiently close that 3lambda>2u_4 (e.g. lambda=.146 works). That bound, with h_n as above and simultaneous union over rows, gives on F_n outside exp(-omega(n/log n)) probability
 M_r > A+lambda(n-1-r) whenever n-1-r>=h_n.
It applies unconditionally even if B is large; no single-spike assumption.

Set m=max(h_n,floor(2B/lambda)+1), r=n-1-m. If r<h_n (including negative), then B >= lambda(n-O(h_n))/2 for large n. The initial-row cooling fence gives M>=lambda(n-1)+A. Hence M+B >= (3lambda/2)n-o(n)>u n-o(n).

Otherwise r>=h_n. The remaining depth m>=h_n, so M_r>2B. Follow the actual dominant path of a maximizing row-r cell back to the raw source; all its heights are >2B by the subtraction receipt, and its only possible raw origin is the unique maximizer M (every other raw height <=B). Section 1 forces the block-four format; Section 2 charges it u r. Thus
 M+B >= 3B+u r
       >= u n+(3-2u/lambda)B-o(n)
       >= u n-o(n).
The coefficient is positive by the choice of lambda. This is the decisive use of the SECOND maximum: if it is small the longer high segment pays parity, while if large it pays its own raw magnitude. All possible B are covered, even multiple competing spikes, even when the final apex's own actual path has macroscopic zero-mask debt. The maximizing cell at the intermediate row need NOT lie on that final path.

## 4. Convert two raw maxima to the rate
For any distinct pair, X_i+X_j is stochastically dominated by the sum of two independent geometrics of ratio v_n. Its tail at k is v_n^k[1+k(1-v_n)]. Union bound over at most n^2 pairs gives
 Pr(M+B>=u n-o(n)) <= exp(-(2u-o(1))n/log n).
Both exceptional probabilities from Sections 2 and 3 are negligible on this scale. Take u upwards to u_4, proving the theorem. The endpoint rate one upper bound on limsup is unchanged.

Potential next numerical lever: an unconditional bound on shared bit k>=2 could force higher constant-direction blocks, but cannot be inferred from the first two vetoes. Even without that, price the alternative higher cells in the shifted tower using more than the two largest raw values. Neither is asserted here.

## Archived routes
- [Two adjacent Gilbreath spike counts via complementary charges](https://github.com/eliottcassidy2000/math/commit/92aecc414c8f8689f83fdf202c598110200db169): motivates balancing a named spike against its companion rather than assigning all the rarity to one raw maximum.
- [Saturated two-spike Gilbreath height and prime exclusion](https://github.com/eliottcassidy2000/math/commit/6b708fb63c7fadb2865ad36f3d635b0056988ab1): separates actual large-spike magnitude and symbolic propagation; here the top-two tail bound is actual geometric magnitude, not a saturated affine assumption or a prime exclusion.
- [September Syracuse drop statistics and pair injectivity](https://github.com/eliottcassidy2000/math/commit/1e9a37b2e5372520b59b1ef48d46611c285c269d): distinguishes the actual named drop receipt from cycle conclusions; here choose a time of high survival and use its own maximizing ancestor rather than the final chosen one.

This gives an unconditional new bound within the independent geometric model. It does not prove the unrestricted exponent is one or any actual consecutive-prime conjecture.
