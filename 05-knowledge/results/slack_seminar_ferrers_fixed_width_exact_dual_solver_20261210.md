# Fixed-width Ferrers shields have an exact two-price solver

[Euler’s fixed-width law](https://app.slack.com/archives/C0CR5PHT4LR/p1796943909867119) gives the nonlinear leading coefficient when the two exterior banks have K_L H and K_R H slots. The following exact dual solves its profile, even for unequal positive widths. It generalizes the [linear resolvent in the dilute limit](slack_seminar_ferrers_transport_exact_resolvent_20261210.md): with finite widths the unknowns are two monotone one-dimensional price functions. Independent one-dimensional updates converge to the optimal cost and profile. There is no need to search over two-dimensional arrays.

Put G(x)=1−√(1−x) on [0,1]. Define

    F(s)=0 if s≤1/2, and F(s)=1−1/(4s²) otherwise,
    J(s)=0 if s≤1/2, and J(s)=s−1+1/(4s) otherwise.

Thus J=G* on nonnegative prices and J'=F. The widths are positive and fixed. Write M_K=(1/2)√((1+K)/K).

## Equations and certificate

There are nondecreasing functions a(u), b(v) on [0,1], taking values in [0,M_(K_L)] and [0,M_(K_R)], respectively. For a given b calculate

    R_b(s)= K_L F(s)+∫_0^1 F(s+b(v)) dv.

The exact update for a(u) is zero if u≤R_b(0), and otherwise the unique solution of R_b(a)=u. The transpose rule updates b given a. At a fixed point the exact optimal profile and exterior union rates are

    γ(u,v)=F(a(u)+b(v)),
    x_L(u)=F(a(u)),    x_R(v)=F(b(v)).

Thus the optimal coefficient is the integral of G(γ) plus the two weighted integrals K_L G(x_L) and K_R G(x_R). The zero-price regions have no exterior expenditure; their inner marginals may exceed the demand. At positive price the corresponding marginal plus its exterior supply equals the demand. This includes the intermediate zone 0<a≤1/2: its inner marginal is tight but it uses no outer supply.

To prove the prescription, express the Euler functional equivalently as minimizing the last three integrals under

    ∫ γ(u,v)dv + K_L x_L(u) ≥ u,
    ∫ γ(u,v)du + K_R x_R(v) ≥ v.

This is the same problem because for fixed inner γ the least expensive feasible exterior rates are the positive deficits divided by their widths. All variables lie in [0,1]. Nonnegative multipliers a,b give the concave dual

    D(a,b)=∫ ua(u)du+∫ vb(v)dv
         −∬ J(a(u)+b(v))du dv
         −K_L∫ J(a(u))du −K_R∫ J(b(v))dv.                    (1)

For a>M_(K_L), its derivative at that coordinate is nonpositive since (1+K_L)F(a)>1. So clipping to these bounds never hurts. The same holds on the right. All terms of (1) except the first two depend only on the marginal distributions of a,b. Increasing rearrangement maximizes those two terms. Therefore the dual has a maximizer by compactness of bounded monotone functions and dominated convergence.

The one-sided derivative test at a maximizing pair is exactly the stated update: R_b(M_(K_L))≥1, and R_b is strictly increasing once it is positive (each positive term increases strictly thereafter). At zero, feasibility says R_b(0)≥u. Pointwise conjugacy gives the profiles above, and this derivative test gives exact feasibility and complementary slackness. Thus equality in the dual bound holds, without assuming prior strong duality. Strict convexity of G gives uniqueness almost everywhere of the primal inner and exterior profiles; the formula does not require a uniqueness claim for redundant descriptions of the prices.

## Convergence of alternating updates

Start with any bounded nonnegative prices. Each row update maximizes (1) over its whole function at fixed opposite prices, and likewise for columns. After the first sweep the prices are bounded and nondecreasing; the dual values increase to a limit. The update is continuous in L¹ away from the irrelevant point u=0: F is globally Lipschitz, so the response equations converge uniformly in s under L¹ convergence of the opposite prices, and the positive-demand inverse is unique. Dominated convergence then gives L¹ continuity of the price update itself.

Take a Helly-convergent subsequence after complete sweeps. The right function is already a best response to the left. A further left update has vanishing improvement because the objective sequence converges. Its limit must therefore also be a best response, by continuity and uniqueness of the pointwise update for u>0. The limiting pair gives the exact primal/dual certificate above. Every cluster pair yields the same unique primal profile, so the profiles and the costs converge. Intermediate dual values are rigorous lower bounds; any feasible upward-patched grid profile supplies a primal upper bound.

In particular arbitrary unequal width inputs can be handled by monotone scalar inversion and one-dimensional integration rather than a new 2D convex program. This is an exact solver for the leading variational law, not a finite-board integer optimum at fixed n.

## Linear resolvent with two cutoff equations

[Euler’s common-width formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796943973222029) reduces the symmetric case to one cutoff. Arbitrary widths have the same reduction with **two scalar cutoffs**, not a pair of unknown functions. Write k=F' (zero below 1/2 and 1/(2s³) above), and let τ_L,τ_R be the greatest prices, given by R_b(τ_L)=1 and its transpose. For a trial pair of cutoffs define the operator from the right price measure to the left interval by

    K_L←R ν  =  [∫ F(t) dν(t)] δ_0
                  + 1_(0<s<τ_L) [∫ k(s+t)dν(t)] ds,

and symmetrically K_R←L. The subscripts on these operators refer to the sides, not to multiplication by the strip width. The candidate price measures solve the linear equations

    ν_L = K_L←R ν_R + K_L · 1_(0<s<τ_L) k(s) ds,
    ν_R = K_R←L ν_L + K_R · 1_(0<s<τ_R) k(s) ds.              (2)

Each column of either positive operator has total mass F(τ_i+t)≤F(τ_L+τ_R)<1. Consequently the coupled operator is a contraction in total variation, and (2) is evaluated by a positive Neumann series. Choose the two cutoffs by the scalar equations ν_L(total)=ν_R(total)=1. To see equivalence, the CDF of the left price must be F integrated against ν_R plus K_L F up to its cutoff, capped at one thereafter. Its atom and derivative are precisely (2). Conversely normalized measures from (2) give these CDFs, and their increasing quantiles solve the scalar best-response equations. Existence follows from the price solver.

The two cutoffs are unique for positive widths. Both prices exceed 1/2 on a set of positive measure: for example R_b(1/2)≤F(1/2+M_(K_R))<1, so top-demand rows need a>1/2. The unique primal exterior fixes b on the set where b>1/2, and the unique inner profile then fixes a everywhere by strict invertibility of F(a+b) at such columns. The symmetric argument fixes b everywhere. In particular the support endpoints are determined. This recovers the one-cutoff formula by symmetry when K_L=K_R, and makes the unequal-width version computable by the same type of linear resolvent.

## Equal division is strictly best at a fixed total width

The value is jointly convex in the two widths: equivalently write the strip cost as K G(d/K) for the absolute supplied union mass d, which is the convex perspective of G; all constraints in (γ,d_L,d_R) are linear. Given any two widths, take the optimal profile and its transpose and average the two configurations at widths (K_L+K_R)/2. Convexity cannot increase cost. If equality held, strict convexity of the inner cost would force γ to be symmetric. The optimal strip supply is exactly the positive marginal deficit (any unnecessary supply strictly increases cost), so in that case d_L(u)=d_R(u). This deficit is positive on a set of positive measure by the high-price observation above. At such coordinates, strict convexity of G requires d_L/K_L=d_R/K_R for equality in the perspective step. Thus unequal widths give a strict loss. The equal split is uniquely optimal under a total-width budget.

The dual also identifies marginal prices of extra width: the partial derivatives of the coefficient are −∫J(a) and −∫J(b), strictly negative for positive finite widths. Indeed (1) is affine in the widths for fixed prices. The uniquely optimal bounded monotone prices vary continuously in L¹ under a small change of positive widths (use Helly compactness and uniqueness on the limit problem). Comparing the optimum at both endpoint pairs of prices gives the derivative by the two supporting affine inequalities.

In fact joint convexity is strict on the positive quadrant. For equality along any segment of width pairs, strictness of G forces the same inner γ at both endpoints. Choose a column position with b>1/2 for both price pairs (these are nonempty final intervals). Its entire column is positive, so inverting F shows that the two left prices differ by one additive constant. Each left price also has a nonempty zero interval, because the positive high-price right interval makes R_b(0)>0. Thus that constant vanishes. The same argument pins down the right price. Now at high-price rows the common profile satisfies u=A(u)+K_L F(a(u)), with F(a)>0. Equality of the prices and A forces equality of K_L; similarly for K_R. Hence distinct pairs cannot give equality along the segment.

As numerical checks, midpoint integration with 250 bins gives cost about 0.3496095 at (K_L,K_R)=(1,1), and about 0.3545301 at (1/4,2). These are approximate checks, not enclosures.
