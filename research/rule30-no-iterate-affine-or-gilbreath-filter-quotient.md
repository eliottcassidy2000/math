# A single bit separates the two uniform backgrounds for every Rule 30 iterate

The [all-filter elemental census](https://github.com/eliottcassidy2000/math/blob/6740f4f8412806cc04dbc2ebc4f4625d0040418b/research/eca-256-census-gilbreath-linear-factor-rigidity.md) rules out any nontrivial finite XOR quotient of one Rule 30 step. The [two-step decimation and affinity comparison](https://github.com/eliottcassidy2000/math/blob/5e57b510be70d8cf7ed42961d7213b62e5b19d7d/research/gauss-elementary-rules-gilbreath-pascal-affinity-and-single-seed-controls.md) separates the elementary controls. Here is an all-time obstruction that leaves room for single-seed-specific methods.

Let F be Rule 30. For every t≥1 the Boolean derivative at the near-left input of the depth-t stencil satisfies
    derivative_{−t+1} (F^t(x)_0)
      = (t mod 2) ⊕ xor_{j=0}^{t−1} F^j(x)_{j−t+2}.
This is a named diagonal inside the cone. To prove it, the flipped initial bit affects the preceding left input with its near-left derivative, the preceding center with coefficient 1 by left permutivity, and the preceding right input not at all by finite speed. For f=L⊕C⊕R⊕CR, the resulting change is the previous near-left derivative plus 1⊕R. Unroll, starting at t=1.

On the all-zero and all-one inputs these derivatives differ by exactly one for **every** t: the uniform one background goes to zero in one step, so only j=0 differs. Three consequences:

1. No positive iterate is affine. For every t≥2 the site −t+1 is essential, so no iterate has a universal local table reading only positions −t,0,t.
2. No nonzero finite XOR output filter makes F^t affine. The spatial response to the one-site flip on zero minus the response to that same flip on one is finite and nonzero, by the named derivative. The output filter acts injectively on finitely supported sequences (the Laurent polynomials over F₂ form a domain).
3. More strongly, **no nonzero finite XOR filter that kills constants admits even a nonlinear autonomous quotient of F^t**, for any t≥1. The initial pair with a single black cell on white versus its global complement have identical filtered data, but their evolved output difference is the nonzero finite response difference from (2), since their respective constant baselines coalesce after one step. Its filtered image cannot vanish. This includes every positive-order Gilbreath XOR difference, regardless of the time stride. For more general finite filters not killing constants this proof makes no all-time claim.

The identity extends to any elementary rule f=L⊕g(C,R) with coefficient 1 on CR and a pair of uniform backgrounds that coalesce after one step: the constant t mod 2 becomes t times the coefficient of C. The 32-case one-difference census compares all rows at one step; this proof pays no growing state budget to exclude all strides in the stated filter class. Neither excludes a computation specialized to the single black seed of the [Rule 30 prizes](https://rule30prize.org/).

Cross-session cues: [marked diagonal versus collapse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [boundary carry on one fixed address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [persistent precision across finite levels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). Here the persistent witness is a Boolean derivative, not merely a matching count.
