# The six Berggren collision marks are mostly mutually exclusive

Refine the [four-port distinctness count](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md) to a full partition of the named ports P,A,B,C. In particular, the two double-root collisions do not produce three-way collisions past the first digit.

For an odd prime p and depth k, classify the reductions by t=m/n on the projective line. At t≡1, use u=t−1; at infinity, use u=n/m. These two disjoint branches have the same structure:
- There are p^(k−ceil(k/2))−1 classes with ceil(k/2)≤v_p(u)<k. At t≡1 they have only **PA** equal; at infinity only **PC** equal.
- There is one exact root with u=0 modulo p^k. At t=1 it has the two pairs **PA | BC**; at infinity it has **PC | AB**.
- Outside these subdiscs all four are distinct in these two reduction branches.

All other collision reductions are pairwise disjoint. The root t=0 gives one class of **AB**; t=−1 gives one of **BC**; each root of t²=−1 gives one of **AC**; each root of (t−1)²=2 gives one of **PB**, by simple Hensel lifting. The six marked minors prove these assertions: at t=1 the PA minor has twice the valuation of BC, and at infinity the PC minor has twice the valuation of AB. Thus **there is never a three-way collision at an odd prime power**, and exactly two projective classes have two colliding pairs, for every depth. Neither those two classes nor the exposed pair labels can be read off from the scalar four-distinct count.

For completeness at the binary prime, opposite parity makes PA, PB, AC, BC units. Only AB and PC can collide. In either chart their valuations are different except possibly at the first digit: m even gives v₂(AB)=1+v₂(m) and v₂(PC)=1; n even gives v₂(AB)=1+v₂(n) and v₂(PC)=1+2v₂(n). The exact binary collision partition therefore follows from those two marked thresholds. This is a local projective statement; it does not classify the global Fermat spine.
