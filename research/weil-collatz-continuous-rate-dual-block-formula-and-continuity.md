# An exact dual block formula: the continuous Collatz rate is continuous

Hardy's [finite-word supremum](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md) gives a lower witness at a single initial height. The [two-sided certificate construction](https://github.com/eliottcassidy2000/math/blob/04067443812dd875d5c200882ef5f1cc93d5189f/research/weil-collatz-continuous-envelope-rate-two-sided-certificates.md) glues a low-height ledger to an asymptotic power. In fact no gluing or adjustable shifts are needed for a convergent sequence of upper bounds: each sufficiently long unshifted weighted block suffices. This also proves left continuity at every positive intercept, not just right continuity from finite survival words.

## Dual formula

Fix b>0. On w≥1 use the increasing affine maps E(w)=w/2 and O(w)=3w/2+1/(2b), and the weak survival convention (kill below 1). Let P_b be their equally weighted killed operator. Write R(b) for the common scalar and full-envelope per-bit rate in Hardy's comparison. The strict convention has the same rate, by prepending one odd letter. Let q be the multiplicative moment minimizer, f(w)=w^q, and ρ its moment value. Then
```
B_t(b) = sup_{w≥1} (P_b^t f)(w)/f(w),
R(b) = inf_{t≥1} B_t(b)^(1/t).
```
This is the upper counterpart to the supremum of unweighted survival roots at a fixed start. The weighted and unweighted sides have matching limits.

**Proof.** The B_t are submultiplicative by positivity, and each B_t^(1/t) bounds the survival rate above since f≥1. Conversely fix R(b)<r<1. As in the resolvent proof, pick ρ<r₀<r and L sufficiently large so P_b f≤r₀ f for w>L. Let H=Σ_{j≥0} r^(−j) P_b^j f. It is bounded on [1,L]: globally P_b f≤r₀ f+C and the scalar survival estimates from start L imply uniform convergence on that interval.

To see the bound at arbitrarily large w, stop on first reaching [1,L]. Before the hit, the t-th discounted moment is at most (r₀/r)^t f(w). The stopped discounted f-moment is at most f(w), since r^(−t)f is a supermartingale until the stopping time, and f≥1 at the hit. The rest of H is therefore at most f(w) sup_{[1,L]}H. This proves H(w)≤C_r f(w) uniformly; it does not require computing the sharper asymptotic coefficient. As P_b^t f≤r^t H, we have B_t≤C_r r^t. Letting t tend to infinity and then r decrease to R(b) yields the formula. If R(b)=1, the same upper limit 1 follows directly from P_b f≤r₀f+C with ρ<r₀<1 and P_b^t1≤1.

## Finite evaluation and continuity

A t-letter word has prefix affine maps d_j w+c_j and terminal map d w+c, with d_j>0,c_j≥0. Put u=1/w, compactifying w=∞ to u=0. Its contribution to the upper block is
```
2^(−t) (d+c u)^q · 1[ d_j+(c_j−1)u ≥0 for all j≤t ].
```
For fixed b the active set changes at finitely many cutoffs. On a live interval its summand is nondecreasing in u. Weak survival means the left limits of disappearing summands are included exactly at the cutoff. Thus the supremum is the maximum over u=0, u=1, and the finitely many cutoffs in [0,1]. The cutoffs are rational if b is rational; the powers are computable reals. In particular, the unshifted blocks alone give certificates for every rational r>R(b), despite not proving the exact equality r=ρ in a finite block (positive odd drift can still make the block norm strictly larger than ρ^t).

For varying b the summand is jointly upper semicontinuous in (b,u): its amplitude is continuous and nonnegative and its live set is closed. A finite sum has the same property, and taking its maximum over the fixed compact interval [0,1] preserves upper semicontinuity in b. Taking the infimum of the upper block roots therefore gives an upper semicontinuous function R(b). On the lower side, finite strict-survival events are open in b; the supremum of their per-bit roots is lower semicontinuous and equals the same R(b), since an initial odd step converts weak survival to strict survival. Hence **R(b) is continuous for every b>0**.

The proof explicitly keeps the non-strict inequalities in the upper observer and the strict inequalities in the lower one. The usual issue of equality at a first-hit edge does not leave a gap between them. As in the [marked parity interval](https://github.com/eliottcassidy2000/math/blob/19ec8829b69bf0700d4f087478a6f020dce84dd5/research/weil-gilbreath-row129-two-terminal-gap-fiber.md), keeping the correct one-sided endpoint is essential. Continuity concerns the real-height parity-tail rate, not a particular integer orbit or a proof of descent.
