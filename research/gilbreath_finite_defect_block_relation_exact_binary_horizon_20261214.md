# Exact finite-defect Gilbreath guards at a binary-written horizon

Start with the top-two palette {0,1,M−1,M}, M≥4, and fix any **finite-support** unit-defect tape. Let j be its rightmost one and Q the first power of two greater than j; for the empty tape the constraint set is empty. For a prefix [0,N] with N given in binary, we can compute both the exact clean-space dimension and whether a clean apex can be high in time polynomial in Q and log(N+2). No prefix expansion is needed; report counts as powers of two. Moreover, for each residue N mod Q the clean-space dimension is **exactly affine in floor(N/Q)** once that block count is at least Q+1, and the affine slopes are the same for every residue.

This complements the [Pascal-orbit entropy classification](https://github.com/eliottcassidy2000/math/blob/54552dd0595a39b19cabad76acd779d5f53b2b6f/research/gilbreath_finite_defect_clean_rail_entropy_pascal_orbit_20261214.md), which determines which slopes are zero and which are one bit per block, and the [single-defect lane formula](https://github.com/eliottcassidy2000/math/blob/a8671e33198d65361338f4db0a2723ca2cd35c63/research/gilbreath_single_defect_exact_dyadic_lane_clean_rank_20261214.md). The new read lets an arbitrary finite pattern choose the relation, includes its exact finite boundary, and also reads the apex rather than just entropy.

## Every all-depth guard is a translate of a two-block check

By the [four-color guard](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md), the rail checks are z^i(1+z)^(t+1) whenever the defect Pascal row has neighboring ones at i,i+1. Their support is evaluated against the top rail vector over F₂. Since the support of the defect tape ends below Q, all its rows repeat with period Q: (1+S)^Q=1+S^Q and S^Q kills that tape. All checks therefore use i≤j−1 and times t=t₀+Qh with 0≤t₀<Q.

For fixed i,t₀ let f(z)=z^i(1+z)^(t₀+1); its degree d is <2Q. The actual checks before horizon N are f(z)(1+z^Q)^h with 0≤h≤floor((N−d)/Q). By a unitriangular Pascal change of basis these have **exactly** the span of f(z)z^(Qh) on the very same interval. This is a finite statement, including the last allowable h; replacing it by arbitrary module saturation before cutting off could charge a row whose ancestors are not available.

Write N=nQ+r, 0≤r<Q, with full Q-site blocks numbered 0,...,n−1, and block n padded with zeros after its first r+1 sites. Each translated base check involves at most two adjacent blocks. Use a single homogeneous relation R⊆F₂^Q×F₂^Q for each full consecutive pair, through starts 0,...,n−2. At the last link, start n−1, keep precisely bases with degree <Q or with degree in [Q,Q+r]. At start n, enforce bases with degree ≤r in the truncated block. These rules retain check multiplicities only through their span; no individual rail choices have been removed. For n=0 there is just the terminal test.

## Exact count and eventual affine behavior

A chain fragment is summarized by its binary linear relation on the two end block states and a single integer d_f: each admissible endpoint pair has exactly 2^d_f internal completions. Compose two fragments by eliminating the shared block. For allowed output endpoints the possible shared blocks form an affine space whose dimension is constant, and this dimension is added to the two old d_f values. Hence composition is associative and is computed by Gaussian elimination on three blocks. Repeated squaring handles the n−1 full links. At the ends, impose the boundary conditions and add the nullity of the end relation to the tracked exponent.

There is also a direct stabilization proof. From a free initial block set P₀=F₂^Q, let P_(k+1)=R(P_k), the reachable terminal blocks after one more full link. These are descending subspaces, and stabilize after at most Q iterations (the first equality persists). The log₂ number of paths per admissible terminal state increases by dim(P_k∩K) at step k, where K={x:(x,0)∈R}. Once P_k=P_* this increment is constant. The final boundary changes only the constant for each r. Thus at n≥Q+1 the exact affine law holds and its slope is dim(P_*∩K) bits per full block. The entropy theorem cited above identifies it as one for a Pascal phase of the single spike and zero otherwise, but the transfer computes the exact finite constants for either case.

## Mark the apex using the same transfer

Factor its Pascal functional as
$$
 (1+z)^N=(1+z)^r(1+z^Q)^n.
$$
Only blocks h that are submasks of n contribute, and on each one the *same* in-block functional from (1+z)^r is used. Carry one extra binary accumulator in the state. Every transition either adds the source block's functional or leaves the accumulator alone. The terminal block is always selected; add it at the terminal condition. For the high-rail count, compare the unrestricted space dimension to its intersection with accumulator zero after that last addition. If the dimensions agree no clean apex is high; otherwise exactly half are. The final height is M minus the known apex defect flag on the high rail.

The switching word for the selected blocks of 0,...,n has a compact grammar. If n=2^k+h, then
$$
 W(n)=W(h)\,0^{2^k-h-1}\,W(h),\qquad W(0)=1.
$$
Compute full subwords once and truncate to the prefix of length n−1 for the ordinary links. The link at n−1 uses whether n−1 is a submask of n, and may have its own truncation relation. The grammar has logarithmic depth; composing subwords and binary-powered zero runs is polynomial in log N. This uses the same linear-relation composition with one extra bit. Counts can be exponentially long, so the output is their integer exponent plus the high-rail decision, not the fully expanded integer.

The replay matches 2,010 direct Pascal ranks and reads horizon N=10^30+7 with defects at positions 0 and 8. It finds **62,500,000,000,000,000,000,000,000,004** free bits and a possible high rail. This is a conditional clean-cone method with finite top defect support. It does not certify recovery after a middle color or assume anything about prime-gap regularity.

## An eventually dyadic-periodic defect tail needs only one extra block

The same compact horizon result is valid if the defect tape is ultimately periodic with power-of-two period, rather than finitely supported. Write it over F₂ as e=e_per+f with e_per periodic and f supported before the start of the periodic tail. Choose a power of two Q divisible by the tail period and larger than the support of f. Then Δ^Q e_per=0 and Δ^Q f=f.

For early times t<Q, all defects and guard checks at top starts i≥Q are periodic in i with period Q, and use at most two adjacent blocks. At starts i<Q put the genuine early checks in an exceptional initial register. For late times t=t₀+Qh with h≥1 use the defect flags of f alone. For each such active i,t₀, the available check polynomials are
$$
 z^i(1+z)^{t_0+1}(1+z^Q)^h,\qquad 1\le h\le \left\lfloor\frac{N-i-t_0-1}{Q}\right\rfloor .
$$
Factor a single (1+z^Q) out, and use the same unitriangular change of basis on the remaining powers. The exact finite span consists of block translations of the new seed z^i(1+z)^(t₀+1)(1+z^Q), whose degree is <3Q. Thus the early tail checks and the late finite-error checks combine into one uniform three-block relation in the interior, with only initial and final boundary modifications.

Use two consecutive Q-blocks as one state; adjacent states share a block that is identified, not recounted. The earlier composition and apex grammar then work verbatim with that two-block state, adding each selected source block's functional just once and finishing the final two blocks at the boundary. This gives a polynomial-in-Q-and-log(N+2) algorithm for eventually dyadic-periodic defects even if their support is infinite. It is the *defect tape* that needs the hypothesis; the rails are not assumed periodic.
