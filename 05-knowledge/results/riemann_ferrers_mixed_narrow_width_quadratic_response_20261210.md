# The mixed Ferrers width edge: universal cusp, coupled quadratic term

Keep one exterior strip dilute and shrink the other to zero. The [mixed capped resolvent](riemann_ferrers_mixed_width_capped_resolvent_20261210.md) gives an exact expansion **through the quadratic term**. The 3/2-power coefficient is still 2/3, as in the [equal-width](gauss_ferrers_equal_finite_width_resolvent_20261210.md) and [unequal narrow-width](https://github.com/eliottcassidy2000/math/commit/426f9978feb99681c5d7f45d3d57e8efbae0311d) results. The quadratic term, by contrast, sees the other strip through its bounded capped-price law. Widening the narrow strip also increases the mass of the *other* side's positive price atom at a strictly positive rate.

## Constants from one limiting resolvent

Use the mixed law's notation G, k=G', H(s)=s−1+1/(4s) for s>1/2 and H=0 otherwise. At zero left width let the left cutoff be infinite. The cross operators T_LR,T_RL use respectively the right interval [0,1/2] and the left half-line. On the left define

    R=(I−T_LR T_RL)^(-1),    A=Rk,    B=Rk(·+1/2),
    J_j f=∫ G(s+j) f(s) ds    (j=0,1/2).

Let a_0,ρ_0 solve

    f_0=a_0 A+ρ_0 B,   a_0=J_0 f_0,   ρ_0=1−J_(1/2) f_0.

The right law is ν_R,0=a_0 δ_0 + (T_RL f_0)dt + ρ_0 δ_(1/2). Write m_1=∫ t dν_R,0(t), and put

    χ = J_0 B/(1−J_0 A),
    η = [1+J_(1/2)B+χ J_(1/2)A]^(-1),
    M = ∫ H(s)[B(s)+χ A(s)] ds,
    ℓ_0 = −∫ H(s) f_0(s) ds.

These are finite, and η>0. Then as left width w↓0, the mixed optimal shield cost is

    C(w,∞) = C(0,∞) + ℓ_0 w + (2/3)w^(3/2)
                       − [1+m_1+η M]w²/2 + O(w^(5/2)).     (1)

The right capped-price atom satisfies ρ(w)=ρ_0+ηw+O(w^(3/2)). The left cutoff satisfies

    S(w)=1/(2√w)−m_1+O(√w).

In particular the next coefficient is not a universal single-strip constant: it includes both the opposite-side mean m_1 and a coupled response M.

## Justification of the limiting law and error estimates

The Neumann inverse is uniformly bounded on the half-line and under truncation, since the full nonnegative symmetric kernel k(s+t) has a strict two-step contraction in the sup norm. For a bounded right interval its left output is O((1+s)^(-3)); writing R as the identity plus T_LR T_RL R shows R also preserves this decay for such a decaying source. In particular A,B are O((1+s)^(-3)). One has J_0 A<1 **also on the full half-line**: compare to F=(I−T)^(-1)k for the unrestricted scalar kernel T. The comparison is strict by at least the nonzero term Tk (the restricted A has only even cross steps), and ∫GF=1 from integrating the scalar resolvent equation. Thus at w=0, a_0=χρ_0 and ρ_0=η, both positive. The right law is normalized because ∫T_RL f_0=(J_(1/2)−J_0)f_0. Its left budget increases from zero to one; differentiation gives f_0. This normalizes the left price law and proves the optimum at w=0 via the same slotwise optimality conditions as in the mixed solver. The expected dual price is finite by the cubic density tail, so the unbounded left quantile presents no dual integrability problem.

For w>0, write S=S(w) and use A_S,B_S defined with the left interval cut at S. If a full source solution decays as s^(-3), removing the tail above S changes the equation on the **bounded** right interval by O(S^(-5)), since k(t+s) is itself O(s^(-3)) there. The uniform resolvent bound, then its decay bound for left output, gives

    A_S(s)−A(s), B_S(s)−B(s) = O(S^(-5)(1+s)^(-3)),  s≤S.   (2)

The left endpoint constraint is exact:

    w G(S)=1−∫G(S+t)dν_R,w(t)=∫[4(S+t)²]^(-1)dν_R,w(t).

As right prices stay in [0,1/2], first S=1/(2√w)+O(1). The scalar atom system for finite S is uniformly invertible, by J_0A<1 and its positive determinant at the limit. Equation (2) and O(S^(-2)) tail masses then give changes O(w) in both atoms and in the total variation of the right law. Expand the endpoint identity using ∫t dν_R,w=m_1+O(w) to get the stated refinement for S.

## The response and envelope calculation

On [0,S] the actual density is (w+a(w))A_S+ρ(w)B_S. Its full-resolvent extension differs from f_0 by O(w(1+s)^(-3)). At zero width

    f_0(s) = ∫ k(s+t)dν_R,0(t)
           = 1/(2s³) − 3m_1/(2s⁴) + O(s^(-5)).

Consequently truncating the full-resolvent extension subtracts w+O(w^(3/2)) from **each** J_j: at this accuracy the missing mass is 1/(4S²)+O(S^(-3)), and G(s+j)=1+O(s^(-2)). Write x=a(w)−a_0 and y=ρ(w)−ρ_0. Subtract the two atom equations at w and zero. With errors O(w^(3/2)) suppressed, they read

    (1−J_0 A)x−(J_0 B)y = (J_0 A−1)w,
    (J_(1/2) A)x+(1+J_(1/2) B)y = (1−J_(1/2) A)w.

Thus y=ηw+O(w^(3/2)) and x=−w+χηw+O(w^(3/2)). Together with (2), on the common interval this yields

    f_w−f_0 = ηw(B+χA)+O(w^(3/2)(1+s)^(-3)).                (4)

For positive widths the derivative of the optimum is −∫H f_w. This follows by comparing the two optimal dual pairs at neighboring widths; their ordered bounded quantiles are compact locally in w>0 and unique, so both affine slopes converge to this one. This is the elementary envelope argument; continuity at zero follows by using the integrable zero-width dual as a lower bound and monotonicity as an upper bound.

Finally the high-price tail missing from (4) contributes

    ∫_S^∞ H f_0
       = 1/(2S) − (1+3m_1)/(4S²) + O(S^(-3))
       = √w − (1+m_1)w + O(w^(3/2)).

The response term (4) contributes ηMw up to O(w^(3/2)), since extending its integral from S to infinity costs O(w/S). Hence the envelope slope is ℓ_0+√w−(1+m_1+ηM)w+O(w^(3/2)). Integrate to get (1). No numerical fit is used. The remaining related question is the full quadratic *matrix* when both widths vanish: the separate 3/2-power terms are already known, but the same linear response should identify the first genuinely mixed coefficient.
