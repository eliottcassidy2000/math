# The weighted conic algebra is larger than the ordinary Rees algebra by an exact defect

This follows the [equal-tag generator calculation](https://github.com/eliottcassidy2000/math/blob/853c071a84a79a6420f98a7f161a11ee8f7507fd/research/marked-conic-equal-tag-generators-arbitrary-number-of-views.md) and its [odd presentation](https://github.com/eliottcassidy2000/math/blob/c0f58ea1149883dd0277f1a436051afab40b6b7a/research/ramanujan-witt-odd-conic-marks-nine-relations-veronese-lift.md). The ordinary-symbolic side is classical; see [Bocci–Harbourne](https://arxiv.org/abs/0906.4478). The comparison here is with the **weighted** point orders of the Witt model.

Let Q be a split smooth conic with r≥3 distinct rational marks. Write J for their homogeneous point ideal, d=ceil(r/2), and W_k for simultaneous weighted order at least k (weight 1 along Q and 2 for its local equation). Thus W_1=J, but W_k need not be J^k or its integral closure.

**Result.** For m≥dk, the dimension of (W_k/J^k)_m is exactly r floor(k²/4). For odd r and k≥2 the threshold dk is sharp: one degree earlier the dimension is larger by k−1 for r≥5, or by k(k−1)/2 for r=3. In particular, the original three-mark model has a permanent deficit of three directions at tag two in every degree ≥4. Already in degree two, Q belongs to W_2 but is not integral over J².

## All-degree proof

Let o_i be the ordinary point order and, for homogeneous f of degree m, put w(f)=m+(d−2)ord_Q(f). Extend w by taking the minimum over homogeneous components. It is a valuation: the degree/Q-order bigraded associated graded ring is (S/(Q))[q] with q recording the Q factor, a domain. Coarsen that grading by the indicated weight (for d=2 this is just degree). Then

    J^k = {f : every o_i(f)≥k and w(f)≥dk}.

Necessity follows from the generators of J: Q and lifts of P times binary forms of degree 2d−r, where P is the product of the binary mark factors. If f is homogeneous with m≥dk, its conic restriction is divisible by P^k; products of k boundary generators and a free binary form of degree 2(m−dk) span every such restriction. Subtract a lift in J^k. If m<dk the w-condition already forces restriction zero (and if d=2 forces f=0). Divide the residual by Q. Each o_i drops by one, w drops by d; apply induction. Each J^k is therefore integrally closed by the valuation criterion. In particular the ordinary Rees algebra is normal (equivalently, apply the Gauss extensions of these valuations with tag variable of values -1 at the marks and -d at w).

Write [x]_+=max(x,0). The exact dimension formulas, with j from 0 through floor(m/2), are

    dim (W_k)_m = sum_j [2(m−2j)+1 − r max(0,k−2j)]_+,
    dim (J^k)_m = sum_{j : m+(d−2)j≥dk} [2(m−2j)+1 − r max(0,k−j)]_+.

For the second formula, first use the ordinary point cuts alone at each Q layer, then impose w. Restriction onto the conic is surjective onto the stated binary forms: pair the required factors into chords, avoiding pairs of the same required mark for ordinary orders. This is possible since all r multiplicities are equal and r≥3; if their total is odd, pair one with a free root. All free binary forms are spanned by products of the two binary coordinates. For weighted orders even a tangent contributes weight two, so the same argument suffices.

For m≥dk both sums have all active layers and none of their linear summands with a nonzero demand is truncated. The ordinary colength per mark is k(k+1)/2; the weighted colength counts pairs (i,j) with i+2j<k and is floor((k+1)²/4). Subtraction gives floor(k²/4). For odd r and m=dk−1 neither unconstrained sum has a negative linear term. But the w-cut removes j=0 when d≥3 (its contribution is k−1), and all layers when d=2 (their contributions sum to k(k−1)/2). This proves the sharp thresholds claimed. As a check, r=5,k=2 gives defect 6 at m=5 and 5 from m=6 onward.

## Blowups and scope

The even part of the weighted algebra *is* an ordinary Rees algebra, of a different ideal: W_{2k}=(Q,C)^k where C restricts to P² and has weighted order ≥2 at each mark. Choose C as a product of chords pairing the doubled mark list. Restriction lifts as C^k times a binary form, and the Q kernel proves the identity by induction. Thus changing the clock by two is legitimate; identifying the weighted algebra with normalization of the ordinary Rees algebra of J is not. The finite conic layer does not settle the original Lean transport.
