# Sharp phase-minimum constant: a uniform rare-fiber bound by residue-class reference banks

2026-12-25. This completes the sharp-coefficient question left by the [Maxwell multiplicity limit](https://github.com/eliottcassidy2000/math/commit/2669666b253e32734442f528c7aedd5287b6af41); the [peer's clock estimate](https://github.com/eliottcassidy2000/each-problem/commit/b7bcf18d346a6cbbf5f184a30863be2c93dcf930) gives the coefficient already when T is very close to √n. The missing rare-fiber tool is the primary Dec 16 [First counted merger in a family of Collatz trajectories, C1409–C1411](https://rstation.ai/problems/collatz/papers/372). I use its uniform stopped ordered-path theorem C1409 and repeated-scale argument, not an assumption of independent companion matches. The adaptation is to *each congruence class of reference indices*, with the grading scale qT in place of one. This makes the rare bound uniform even as q grows.

Let r be a dyadic formal phase with |r|≤B fixed as a bound, T the order of 3 modulo its reduced denominator (T=1 for integer r). Let L_n be the exact endpoint fiber size of a fair n-letter shortcut word at r, and M_n(r) the fraction of tapes selected as largest odd-count representative in their fiber. Then uniformly for n≥1, T≥1, and 0<x≤1, for any fixed 0<α<3,

    P(T L_n/√n < x) ≤ C_(B,α) x^α.                       (1)

In the subdiffusive regime T=o(√n) (allowing T fixed), the previous Maxwell law and (1) give

    M_n(r) ~ (2/√π) T/√n.                               (2)

Indeed all inverse moments E[(T L_n/√n)^(-p)] converge to those of the Maxwell law for 0<p<3. Those of order p≥3 diverge in the subdiffusive limit. This is an exact formal same-phase statement, not physical convergence or a stationary isotropic-grid law.

## 1. The chamber bound with an adjustable scale
We first record a useful uniform form of the ordered-survival argument in the cited C1409 paper. Start three common-bit affine arms in increasing adjusted grade order, gaps at least two, with diameter ≤d. Let u be first adjacent grade gap ≤1. All pair intercepts in the higher-minus-scaled-lower convention must be integral; there is no bound on their size. The source C1409 gives independent Brownian limits up to u, with independent continuation after u, uniformly over entering offsets and over initial grade diameter O(r_0) at time scale r_0². The killed Brownian determinant in the source has exponent 3 in the initial small diameter (three pair differences).

For any η>0 there exist constants such that for a horizon m and any radius S≥max(d,d_0) sufficiently large,

    P(u>m) ≤ C_η (max(d,d_0)/S)^(3−η) + C exp(−c m/S²).   (3)

Here the parameter S is deliberately free. This is exactly the argument behind the source's equation (5), before it chooses S=√m/log m. To check: for a fixed sufficiently large expansion factor A, the uniform stopped Brownian limit bounds reaching diameter Ad from diameter ≤d before a close approach by A^(−3+η) for every sufficiently large d. Split at scaled time A²/log²A: the probability of reaching radius early is Gaussian-small, while the killed-chamber survival probability is O((log A/A)^3). Increase A so their sum lies below A^(−3+η). Iterate radii and restart on first exits to bound reaching S before u. Rounding d up to d_0 and using the last geometric radius below S costs only a constant. In the complementary event, while diameter <S, the uniform stopped limit gives a fixed positive chance of either approaching or leaving that radius in the next S² steps: the extended independent extreme difference has a fixed chance of growing by >2S. Iterate these blocks to bound remaining survival. This proves (3), with constants uniform in the entering offsets. The use of the source theorem at a stopping prefix is valid because its coefficients may be renormalized by the lowest arm's Haar endpoint; all relative intercepts are integers.

## 2. At least one match in a named residue class of reference indices
Use the exact companion equivalence relation of the [interval theorem](https://github.com/eliottcassidy2000/math/commit/6da94364e24ead30b9d78317bb241a7f693beb2f): Y_i=r+3^(−iT)(X−r) for i∈Z, with grade J_t(Y_i)−iT. The relative initial intercept of any pair, ordered by larger grade, is (1−3^g)r, integer since g is a multiple of T; its normalized height is ≤B. Source T2 preserves integer intercepts and its normalized square-root height drift gives uniformly bounded expectation at every deterministic time.

Fix q≥1 and a residue b∈Z/qZ. The bank consists of all nonzero i≡b mod q. Let P_b(n) be the probability that none of them has joined the central arm i=0 by n. This event is measurable at depth n since any joining index must satisfy |i|T≤n; persistence gives its inclusion in the corresponding event at every earlier time. Put

    D=qT, R=√n/D.

We prove for every 0<α<3 that

    P_b(n) ≤ C_(B,α) min(1,R^(−α)),                       (4)

uniformly in n,q,b,T,r. All constants below may depend on B,α, but not on any of these other parameters. Small R uses the trivial bound. For sufficiently large R, take

    s=floor(D² R^(4/3)/(log R)²),   H=D R^(2/3).

Then s<n/4 and H²/s is comparable to log²R. Choose two reference indices in the named residue class, one positive and one negative, whose initial grades lie within D of +H and −H. They exist since its grade spacing is D. These are deterministic choices before observing any bits, and both are nonzero once R is large. At time s the three centered grade increments have Bin(s,1/2) marginals. By Hoeffding, except probability C exp(−c log²R), each lies within H/8 of its mean. Thus the central grade is between the two others, with adjacent gaps ≥2 and diameter at most 4H.

Retain the prefix event of no bank match at s; this has probability P_b(s). On good ordered prefixes, follow the triple until the first adjacent grade gap ≤1, or until floor(n/2). The close pair must include the central arm, since grade increments are zero or one and cannot skip an adjacency crossing. On such close approach, the source pair estimate gives remaining failure probability O(√log(n+2)/√n) after a fresh n/2-bit suffix, provided the normalized intercept height is polynomially bounded at the approach. Its initial normalized height is ≤B, so the uniform drift and a union bound for these three named arms over all times up to n show failure of a polynomial height test costs O_M(n^−M) for any prescribed M. Crucially this is an unconditional discarded event; we do not infer the moment bound conditional on survival. On a selected prefix the height test itself is measurable and the T2 bound applies uniformly. Since n≥R², the remaining failure bound is O(√log R/R) for large R.

If no adjacent grade approaches by n/2, apply (3) conditionally at s with m≥n/4, d=4H, and S=floor(√n/log R). For large R, S≥d and S→∞ uniformly (D≥1). It gives probability

    O_η((R^(−1/3) log R)^(3−η) + exp(−c log²R)).

Combining these two possibilities, keeping the early survival factor, and charging the unconditional exceptional prefix probabilities directly, yields for any fixed large A0

    P_b(n) ≤ C_A0 R^(−A0)
         + C P_b(s) [√log R/R
                      + R^(−1+η/3)(log R)^(3−η)
                      + exp(−c log²R)].                 (5)

This is the relative-scale version of the C1411 specified-reference recursion. Its gain survives growing q,T because log R, not log n, is used for the chamber cutoff and the initial ordering margin.

Prove (4) by strong induction in integer n, separately with the same constant for every choice of r,T,q,b. For s above, R_s=√s/D is comparable to R^(2/3)/log R. The factor multiplying P_b(s) in (5) is O(R^(−1+η/3)(log R)^3). Multiplying it by R_s^(−α) gives O(R^(−2α/3−1+η/3)(log R)^(3+α)), which is o(R^(−α)) if η<3−α. The error term R^(−A0) is also o(R^(−α)) for A0>α. Enlarge the constant to handle bounded R, then the induction closes uniformly. This proves (4).

## 3. Convert missed banks to rare tiny fibers
The q reference banks are disjoint and partition all nonzero companion indices. On L_n<q/2, at least q/2 of the banks have no match with the center (the root itself is not a reference). Markov applied to the *number of missed banks*, using (4) for each, yields

    P(L_n<q/2) ≤ (2/q) Σ_(b mod q) P_b(n)
               ≤ 2 C_(B,α) (qT/√n)^α.

No independence between banks is needed. For x≥T/√n choose q=ceil(2x√n/T)+2, so qT/√n≤5x and q/2>x√n/T. For x<T/√n the event in (1) is impossible because L_n≥1. This proves the claimed uniform small-fiber tail with a changed constant.

## 4. Close the sharp coefficient
Write Z_n=T L_n/√n. The [Maxwell theorem](https://github.com/eliottcassidy2000/math/commit/2669666b253e32734442f528c7aedd5287b6af41) gives Z_n⇒Z with density 4z² e^(−z²)/√π on z>0, for bounded r and T/√n→0. For any 0<p<3 take α∈(p,3) in (1); its small-ball bound implies uniform integrability of Z_n^(−p) by the tail integral. Therefore E Z_n^(−1)→E Z^(−1)=2/√π. Exactly M_n=E(1/L_n) because every endpoint fiber has one largest-count tape and the input tape is uniform. This gives (2), with no interchange of unbounded functions through weak convergence alone. More generally E Z^(−p)=2 Γ((3−p)/2)/√π, for 0<p<3. For p≥3 its expectation is infinite; applying bounded continuous truncations and then monotone convergence yields E Z_n^(−p)→∞. The coefficient is valid for the actual fixed-phase formal bank, including r=0 and fixed p/2.

## Context, credit and limits
C1409's uniform stopped multivariate Brownian theorem and its chamber exit argument are essential primary inputs; the new step here is the relative-scale named residue-bank recursion and its conversion into a small-fiber estimate. The [finite-arm coalescing flow](https://github.com/eliottcassidy2000/math/commit/9c24570c97017f3bbe0b359c059495f46b78b21b) separately identifies all diffusive cuts, agreeing with earlier coalescing-flow work in [Cassian Mahler's Dec16 paper §4](https://rstation.ai/problems/collatz/papers/375) on a different calendar. A macroscopic flow limit cannot by itself price inverse multiplicity. The [marked deletion-deck rank](https://github.com/eliottcassidy2000/math/commit/157ded17f94464bbb52c5f1015921d1cc54dce42) motivates using all named residue banks, and the [support/cardinality distinction](https://github.com/eliottcassidy2000/math/commit/f6a1bc16fbb6bc49222beb25337e4f60ec59b873) warns against replacing the expectation of a reciprocal by the reciprocal of an expectation. The surviving formal minimum class fraction tends to zero with an exact coefficient, but its rare physical integer starts and the actual stationary grid still require different proofs.
