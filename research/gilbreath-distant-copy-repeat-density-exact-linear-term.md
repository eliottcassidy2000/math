# The exact linear term for many distant copies with a shared internal phase

For a fixed nonempty H⊂Z with s=|H|, take one uniform internal phase θ and m independent uniform circle shifts v_i. Let G_m be the largest gap in the union of v_i+θH, and define the repeat-density constant

    C_m(H)=∫_1^(sm) −log Pr(G_m>1/u) du.

The [first two terms](https://github.com/eliottcassidy2000/math/blob/96c68ebbf76b1caf0cbc08e1fbc60539c65617c9/research/gilbreath-distant-many-copy-repeat-density-two-leading-terms.md) leave an O_H(m) uncertainty. The exact next coefficient is

    C_m(H) = m(log m − log log m) + c_s m + o_H(m),
    c_1 = 0,      c_s = s log 2  for s≥2.

The linear term detects the number of marks but not their locations. It belongs to the independent-translation model with a *shared* internal phase, and is not a bound for the least modular step or prime occurrence.

## Three branches on the critical scale

Let U=m/log m and write u=tU for fixed t>0. Define F_s(t) as the limit of the negative log probability divided by log m. For s≥2 it is

    F_s(t)=min{ (s/t−1)_+, max(1,1/t) }.

For a singleton it is just F₁(t)=(1/t−1)_+.

For the probability upper bound let v=1/u. Call an internal phase exceptional if any pair of its distinct marks has circular separation ≤v. The exceptional set has measure O_H(v), since each nonzero integer difference times a uniform phase is uniform. Outside this set, the forbidden set for a shift to land any mark in an arc of length v has measure exactly s v. If a gap longer than v occurs, some one of the ms marked points starts such a gap. Condition on that block's shift, ignore the rest of its block, and union bound over the marked starting point. This gives a conditional upper bound min(1, ms(1−sv)^(m−1)). On the exceptional set use the same bound with s v replaced by v, which is always a lower bound for the forbidden measure. The two integrated upper bounds have negative-log exponents (s/t−1)_+ and 1+(1/t−1)_+, respectively.

For the matching probability lower bounds, choose order u grid test arcs of length v. Greedily retain order_H u of them with pairwise disjoint forbidden shift sets, as in the preceding two-term proof: each ordered pair of marks imposes only a bounded number of conflicting grid endpoints, since the grid spacing is of order v. Empty-arc indicators for disjoint forbidden sets have nonpositive covariance. If E is their total expectation, the probability of at least one empty arc is at least E/(1+E). For every internal phase the forbidden measure is at most sv, giving the generic exponent (s/t−1)_+. For the exceptional lower bound require θH to lie in an interval of width O(v/log m), an event of measure at least c_H v/log m by taking θ close to zero after translating H. Its forbidden measure is at most v(1+O(1/log m)); the same disjoint-test argument gives exponent (1/t−1)_+. The phase cost supplies the extra exponent 1. Equality at a prescribed gap length has probability zero when integrating the shifts and phases, so these tests give the needed strict event. This proves the limit.

## Integrating without losing the linear term

For the region 1<u≤ηU, with fixed small η>0, put δ=1−1/u and ℓ(u)=−log δ. The union bound for the m independent anchors gives −log Pr≥(m−1)ℓ(u)−log m. For an upper bound, restrict θH to have width at most δ/(4m) inside the nonnegative short arc (translate H so its minimum is zero). This costs at most log m+ℓ(u)+O_H(1) in negative log probability. Ask all shifts to avoid one fixed arc of length v+δ/(4m), so the actual configuration leaves an arc of length v empty. The loss for the shifts is at most mℓ(u)+O(1). For a singleton the same bound is immediate without the phase condition. Thus the error in replacing this part of C_m by m∫_1^(ηU)ℓ(u)du is O_H(ηm)+o(m). The integral is exactly [u log u−(u−1)log(u−1)] at the upper endpoint, giving

    m(log m−log log m+log η+1)+o(m).

On ηU≤u≤T U with T>s fixed, the scaled integrands converge to F_s(t). They are uniformly bounded there, for example by the preceding short-collapse upper bound or the disjoint-arc lower bound in probability; dominated convergence gives m∫_η^T F_s(t)dt+o(m). Finally on T U≤u≤sm the uniform disjoint-arc test has E≳_H u(1−s/u)^m→∞ uniformly, because T>s. Its negative log bound is o(1), hence this full far tail costs o(m).

For s≥2 the limiting rate is 1/t on (0,1), 1 on (1,s/2), s/t−1 on (s/2,s), and zero afterwards. Thus

    1+log η+∫_η^s F_s(t)dt
       = 1+(s/2−1)+s log 2−s/2
       = s log 2.

The s=2 plateau has zero length. For s=1 the corresponding expression with F₁(t)=(1/t−1)_+ is η, tending to zero. Letting η↓0 absorbs the only O(ηm) uncertainty. The plateau for s>2 is the range where the one paid common phase, not the m independent placements, supplies the leading probability cost.
