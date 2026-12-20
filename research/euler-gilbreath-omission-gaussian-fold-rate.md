# The Gaussian fold loses its extra signal at an exact square-root rate

In [Weil's finite-omission limit](https://github.com/eliottcassidy2000/math/blob/deffbbf2809956cdbb4874347ba4c108cb920088/research/gilbreath-three-quarter-minus-one-folded-critical-window.md), omit j dyadic extra reads and take the critical row-length limit first. Write q=j and let λ>0 be the paired information parameter. The limiting experiment has a paired Gaussian likelihood A=exp(G−λ/2), G~N(0,λ), and an independent folded extra likelihood

    B_q = exp(−λ) ∏_{i=1}^q cosh(√(2λ/q) Z_i),

with independent standard normals Z_i. The TV distance of the joint limiting experiment from its paired-only counterpart (same A, but replace B_q by 1) is exactly (1/2) E|B_q−1|, since A≥0 and E A=1. As q→∞ through powers of two,

    (1/2) E|B_q−1| ~ λ / √(π q).

This is the cost of erasing the extra component, not the difference between the two testing distances from uniform. It is an iterated limit, not a claim of a uniform asymptotic for simultaneous q and row length.

Proof. The expansion log cosh x=x²/2+O(x⁴) is valid with an absolute global remainder bound (use Taylor near zero, and |log cosh x|≤|x| away from zero). Therefore

    √q log B_q = λ/√q ∑(Z_i²−1) + o_P(1),

because the expected scaled fourth-order remainder is O_λ(q^(-1/2)). The central limit theorem and the delta method give √q(B_q−1) ⇒ N(0,2λ²). For uniform integrability, E B_q=1 and E B_q²=cosh(2λ/q)^q, by an elementary Gaussian moment calculation, so q E(B_q−1)²→2λ². Taking absolute first moments gives the constant. This quantifies the collapse of the hidden-sign mixture without assuming anything about prime residues.

## The observable advantage above the paired curve is smaller

Let T_q be the testing TV of A B_q against the uniform reference, and T_pair that of A. Then

    T_q − T_pair ~ λ^(3/2) exp(−λ/8) / (√(2π) q).

Indeed set f(b)=(1/2)E|bA−1|. For b>0, differentiating at the likelihood crossing gives f''(b)=p_A(1/b)/b³, with p_A the smooth lognormal density. In particular f''(1)=exp(−λ/8)/√(2πλ). The linear term averages to zero since E B_q=1. The Taylor remainder divided by (b−1)² is globally bounded for b≥0 (locally by smoothness and remotely since f is 1/2-Lipschitz). The variables q(B_q−1)² are uniformly integrable: they converge in distribution to the square of the stated normal, and their expectations converge to its second moment by the exact chi-square identity. Thus Taylor expansion averaged against B_q gives q(T_q−T_pair)→λ² f''(1). Keeping the marked paired score smooths the observable gain from order q^(-1/2) down to order q^(-1).
