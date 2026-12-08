# The three outgoing prime families: sign, margin, and torus-phase recurrence

This continues the [4–5 compact filter](../rh_four_five_compact_filter_20261208/README.md). Here the sign is proved as a consequence of the existing verified ordinary RH theorem, not as a new independent RH proof. [Lean FRO and Mathlib's joint statement](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) certifies Alpöge's proof of Mathlib's RiemannHypothesis. [Sutherland's completed verification](https://math.mit.edu/~drew/shortgrh/) checks the shorter versions against the same statement as well. The further results below isolate an explicit finite filter, prove a quantitative sign margin, and show independently why a single prime family is sufficient for the converse.

## 1. An explicit two-by-two filter proves the sign

Keep A(X)=sum_(p<=X)(X−p)log p, r=5/4, and P_r(X)=[A(rX)−r²A(X)]/(rX). Use only c in {1,4,5,20}:

    U(X) = (1/4) sum_c c^(−1/2) P_r(cX).

I claim U(X)>0.003 sqrt(X) for every sufficiently large X, and therefore at all sufficiently large knots of each outgoing family. To prove it, use the now-verified RH in the first-prime explicit formula. With z=sqrt(5/4), its constant bias is b_r=(2/3)(r−z). A zero rho=1/2+i gamma has normalized oscillatory weight bounded in modulus by (r+z)/|rho|² before filtering. After filtering it is multiplied in modulus by |cos(gamma log(4)/2)cos(gamma log(5)/2)|. This two-clock factor has modulus at most one, so for the entire tail retain the exact zero weight C=sum |rho|^(-2)=2+gamma_E−log(4pi)<0.046192.

We only need two exceptions to that crude factor: at gamma_1∈[14.13472,14.13474] the filter factor is <=0.35, and at gamma_2∈[21.02203,21.02205] it is <=0.15. The intervals are coarse versions of the first ordinates in [Platt's verified zero data](https://www.lmfdb.org/zeros/zeta/Source). An outward-rounded trigonometric replay checks both factors over the entire two intervals. Counting the conjugate pair for each gives

    U(X)/sqrt(X)
      >= (2/3)(r−z) − (r+z)[0.046192
              −0.65*2/(14.135²+1/4) −0.85*2/(21.023²+1/4)] − o(1)
      > 0.0030849 − o(1).

This uses no approximations for the higher phases and no zero spacing assumption. It proves the eventual sign with a strict quantitative margin. It does not supply a numerical starting prime.

For the exact outgoing knots multiply U by 4rX. The positive A terms are at scales 5/4,5,25/4,25 and the negative terms are at scales 1,4,5,20. At shared scale 5 the net coefficient is 5^(-3/2)(r^(3/2)−r²)<0. The outgoing scales are therefore only 5/4,25/4,25, giving the requested three families

    X = 4p/5,  4p/25,  p/25.

All other bends are downward. The established RH theorem also makes the reciprocal-quartic defect identically zero by the preceding [quartic calculation](../rh_mobius_quartic_prime_area_20261208/README.md). Neither consequence is an independent proof of RH.

## 2. Archive transfer: slope closure versus marked boundary

Read through the [frozen torus-knot rotations and Golay shadows](https://github.com/eliottcassidy2000/math/commit/228fa8278e3997e7e8dfe2d1b2709e57a691b43c), the [audited cover slopes and winding](https://github.com/eliottcassidy2000/math/commit/942626a6e494611d6d377cd4c35cd3ef90e1fc9d), [level-seven cable markings](https://github.com/eliottcassidy2000/math/commit/aa9e0955b0c91261f9dfa747b276b1f518f432ad), [the level-11 trefoil peripheral fillings](https://github.com/eliottcassidy2000/math/commit/fd5ec53ae513c86b72777387cfec32a295eedec5), [the Alexander fiber fan](../../../01-canon/theorems/THM-2317-alexander-fibre-fan-and-prime-marked-gordian-quotient.md), [the tournament primitive-walk product](../../../01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md), and [Collatz half-turn braiding](https://github.com/eliottcassidy2000/math/commit/ccefcf1f80fc112022c8da82f900d07e5afab440). Also checked the newer [9/4 sparse Hankel and prime-knot note](https://github.com/eliottcassidy2000/math/commit/eae2e99a5a2ed8e855d99bc87bf1d0a66518c72f), whose concavity test checks the whole outgoing boundary.

The exact bridge is the marked pair of shift generators, not a homeomorphism between a knot complement and the primes. On a finite chart closing a primitive (u,v) slope mod N makes loops. On the prime chart, wraparound changes the height by factors 4^N or 5^N, so those returns cannot be substituted for the real outgoing edges. More generally r=4^u 5^v>1 shifts the integer chart by (u,v). Overlap coefficients remain negative, and for an N by N board the outgoing family count is N²−(N−|u|)_+(N−|v|)_+. For (−1,1) this is 2N−1. Keeping the cutoff, rather than taking the torus quotient, is what leaves the actual prime knots.

## 3. Independently of RH: one fixed prime family suffices

Fix r>1 and any finite 4–5 filter, and call its output U(X). For every constant c>0, eventual U(p/c)>=0 on just that one prime-scaled family already implies ordinary RH. This does not need the concavity argument, and applies even when c is not one of the outgoing scales.

Proof in case RH fails. Write beta_* for the supremum of the real parts of the zeta zeros. The spectral coefficients of U are O((1+|gamma|)^(-2)) with filter-dependent constants. In fact the signed Riesz means are a sum of these zero terms plus an O(sqrt(X)) contribution from prime powers and the explicit-formula remainder. For Y comparable to X and h=|log(Y/X)|<=1/2, the difference of each exponential term is bounded by X^beta times a constant times min(1, |rho|h). Splitting the sum at 1/h and using the usual zero count yields

    |U(Y)−U(X)| << X^beta_* h log²(2/h) + sqrt(X).

This is stronger than a crude Lipschitz estimate with X in place of X^beta_* when beta_*<1. In particular it needs no rightmost zero attaining the supremum.

The existing Landau argument gives arbitrarily large negative values below −X^theta' and positive values above X^theta', for any 1/2<theta'<beta_*. Indeed there are off-line poles to the right of theta', and the finite filter cannot cancel them; neither a negative nor a positive polynomial bound can hold eventually without creating a real singularity. Given any theta in (1/2,beta_*) and any fixed nu in (7/12,1), choose theta' in (theta,beta_*) with theta'>beta_*+nu−1. On an interval [X,X+X^nu] starting at one of those spikes, the preceding bound is o(X^theta'), so the entire interval retains the sign with magnitude at least X^theta for large X. The [prime number theorem in short intervals](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) supplies order X^nu/log X primes in [cX,c(X+X^nu)] for every such fixed c. Even just existence in this interval would suffice. Therefore each fixed family sees both arbitrarily large signs (in clusters), contrary to eventual nonnegativity. Alternately use [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) for the weaker conclusion of at least one spike on the prime mesh, with any nu>0.525.

This gives a sharper proof obligation for an independent arithmetic approach: for the concrete two-by-two board, any one of its three families is sufficient. It is a reduction of the target, not an independent proof of positivity on that family.

## 4. The torus recurrence if a rightmost line is attained

For the conditional counterfactual that RH fails and beta_* is attained, the normalized stream U(e^t)e^(−beta_* t) is a nonzero real uniformly almost-periodic function plus o(1). Its frequencies are the ordinates of the zeros on that line; the lower zeros go to zero by dominated convergence. Each retained coefficient is nonzero, and its zero-frequency coefficient is zero (zeta has no real zero in (0,1)). Distinct coefficients can be read by Cesaro projection, so the function takes both signs: one sign and mean zero would force each Fourier coefficient to vanish.

A finite truncation of the phase vector lives on the compact subgroup that is the closure of t -> (exp(i gamma_1 t),...,exp(i gamma_k t)). It need not be the whole torus or a closed torus knot. Compactness covers this closure by finitely many translates of any neighborhood of the identity, so simultaneous near-returns have bounded gaps. Choose a finite truncation with uniformly small tail and compact sign intervals. Near-returns replicate them, with their signs, at bounded gaps in log height. No rational independence conjecture occurs in this argument. Ordinary PNT in the resulting fixed-ratio intervals implies **positive lower relative density among primes of each sign** for every fixed scaled-prime family, in this counterfactual. Without attainment, the short-interval proof above gives clusters but does not claim a fixed log recurrence rate.

The genuine use of the knot work is carrying two phase coordinates and their marked slope without falsely closing the height direction. For the actual zeta function the requested sign follows from the verified theorem and the explicit two-clock margin; the new prime-mesh converse explains how sparse an independent sign proof would have to be.
