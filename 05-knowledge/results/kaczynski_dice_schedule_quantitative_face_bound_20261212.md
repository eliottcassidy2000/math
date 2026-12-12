# A common finite face bound for arbitrary strict dice schedules

2026-12-12. Combine the [pinned dice schedule proof](https://github.com/1337isnot1337/solved-conjectures/blob/331d507250573e018bd5cc87ed4a5f98945dabf3/research/jeffries-dice-tournaments/proof.md) with [Euler's sparse high/pooled low encoding](https://github.com/eliottcassidy2000/math/commit/b11e2208d90f304f496b9858b96baee7b69f5dc2). For n>=2, m>=1, every strict tournament schedule at roll counts 1 through m is realized by integer-labeled fair dice with a common **(nm)^{O(m)} number of equiprobable faces** and **O(m log(nm)) label bits after the final draw reduction**. Repeated labels are allowed. There is also an explicit cube of exactly realizable rational margins, including zero entries. The face bound is for strict schedules, not for arbitrarily prescribed exact rational margins or exact ties after rounding.

## The witness that bounds linear interference

Use the pinned four rows A,B,C,D per (pair,r) with sign-row mass p=1/[8m(n−1)]; B and C have low sign means x_g and −x_g. Let F(x) be the array of signed margins using Euler's pooled low registers. Its high-tie set is exactly the original high-tie set. Nonzero high differences give zero total by symmetry, and on ties F is a signed payoff in [-1,1] multiplied by the indicator of the high tie. Its parameter dependence is entirely in the independent low sign likelihood factors 1±x_g relative to x=0, with at most 2t factors at any t<=m. In particular F(0)=0. The triangular identity from the pooled construction gives diagonal d_r=2r p^{2r} and no dependence on other time-r variables or later variables. Also d_*=d_m is the smallest diagonal.

Write J=DF(0). At a high tie, the signed row counts of a gadget satisfy A=(r−1)B, D=rB, C=0. On the subevent B=0, the signed counts of both B and C vanish separately. Swap the B and C row labels for that gadget, keeping all high signs and low signs. This preserves the high tie and **keeps** the pooled low read unchanged. At x=0 the outcome probability is unchanged, but the score for that variable, the sum of its B low signs minus the sum of its C low signs, changes sign. The derivative therefore cancels on B=0. This is a different involution from the one negating the late low payoff in the triangular proof.

On B nonzero both owners must be present. For the same pair and r<t, selecting r positions on each die suffices to witness r−1 A rolls and one B roll on one side and r D rolls on the other, all with one common high sign. These positions exist by the signed-count constraints. A union bound over the subsets, the B position and the sign gives probability at most
```
2r p^{2r} binom(t,r)^2 = d_r binom(t,r)^2.
```
The score has magnitude at most 2t. Thus J is already block diagonal by pair, and (J D^-1) has unit diagonal and off-diagonal entries bounded by 2t binom(t,r)^2 for r<t; here D is diagonal with entries d_r, not the gadget's D row. In particular these entries are at most L^{t-r}, L=2m³. The inverse of this unit lower triangular matrix has sup-norm at most M=(4m³)^m: expand by decreasing time chains; a gap j allows 2^{j−1} chains, each costing at most L^j. This is the point of counting the witness rather than bounding a generic triangular inverse by reciprocals of all its diagonal entries.

## An explicit inverse neighborhood

For ||x||∞<=1/(4m), the product likelihood has second directional derivative, in any two unit sup-norm directions, bounded by
```
(2m)(2m−1)(1+1/(4m))^{2m−2} < 8m².
```
The same bound applies coordinatewise to F because the payoff has absolute value at most one. With y=Dx, write F(D^-1 y)=J D^-1 y+R(y). On ||y||∞<=delta, delta=d_*²/(16m² M), the remainder has sup-norm Lipschitz constant at most 8m² delta/d_*², by integrating the Hessian from zero. Here delta/d_*<=1/(4m). Consequently for every ||w||∞<=eta, where
```
eta = delta/(2M) = d_*²/(32m² M²),
```
the map y -> (J D^-1)^-1(w−R(y)) sends the closed delta box into itself and has Lipschitz constant at most 1/2. Its fixed point realizes w. For rational w the original scalar triangular recursion (time by time) shows that the same solution is rational. This derives the explicit cube without solving a fixed point over the rationals.

## Faces and labels

For strict schedules choose target entries ±eta. Round each x to a multiple of 1/Q with Q=ceil(8m/eta), keeping the rounded values in [-1,1]. Couple each low sign by a uniform variate shared by the two laws. A biased sign changes with probability at most ||change in x||∞/2, so any margin changes by at most 2m/Q<=eta/4. Let P=1/p. The rounded signed rows now have a common probability denominator 2PQ, so that many equiprobable faces suffice before jitter. Apply the pinned proof's independent uniform jitter with K=ceil(4/eta) choices per face. It leaves the margin unchanged and bounds the draw probability by 1/K<=eta/4, giving a strict win majority wherever requested. The common face count is 2PQK. Since log(1/eta)=O(m log(nm)), this proves the face bound. The jitter multiplier mK+1 adds only O(m log(nm)) bits to Euler's pre-jitter bound.

A small exact arithmetic receipt: for n=3,m=2, p=1/32, d_*=1/262144, M=1024, eta=2^-63, Q=2^67 and K=2^65, so the formula gives 2^138 equiprobable faces. These crude constants certify existence rather than practical die sizes. In a finite check the false shortcut “all early Jacobian entries vanish” must not be imposed: only the B=0 event or different owner pair cancels automatically. The active B event is retained and charged by its actual r-position witness.

Archive cues: [admissible Jacobian inverses for compact tournament gaps](https://github.com/eliottcassidy2000/math/commit/9d5bae74), [shallow dyadic Newton–Smith factors](https://github.com/eliottcassidy2000/math/commit/c670f133), and [level rounding for pair-hard lie banks](https://github.com/eliottcassidy2000/math/commit/e5765070). The transferable steps are the normed local inverse, the time-weighted triangular normalization, and quantization only after measuring the available slack.
