# An all-depth angular spill bound beyond quadratics

[Hardy’s all-depth proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c53755ca2f53ef916f9840bb10fded9ae73e04a/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md#all-depth-theorem-low-rank-words-remain-no-gain) keeps the low-rank words rigid under both conditions (j−1)ρ≤p−j and (j−1)ρ≤j. Counting the **entire support** of a bad child polynomial removes the second condition. In the same balanced rank-two terminal **transpose** model, prescribe a nonzero degree-j binary word at depth one, fix the remaining leading digits to zero, and allow every reciprocal input layer. Let ρ be the minimum number of weighted projective powers representing the word. Put

    c=p−j,    a=(p−1)ρ,    q=cρ,    δ=(j−1)ρ.

If δ≤c, then the exact unrestricted spill through every D, 2≤D≤b, is

    (D−2)a+q.

For j=3 this covers rank two cubics already at p=7 (a=12, q=8), and **every binary cubic for p≥11** (four distinct projective powers span, so ρ≤4). For X³+Y³ at p=7 the rank is two: a rank-one form would have a nonzero mixed coefficient unless only one variable occurs. The depth-five cost is therefore 44, attained by (12,12,12,8). More generally the result covers every word of degree j whenever p≥j²+j−1, since the rank is at most j+1. The statement counts actual scalar changes with every reciprocal layer allowed; it is not a projective Lean transfer.

## Block facts and induction budget

Use the [terminal transpose block formula](https://github.com/eliottcassidy2000/math/blob/05e412fa50a468d5e0dcb4448d440eb28f943ffe/research/ramanujan_angular_transpose_terminal_mixed_layer_digit.md) and coherent marks. For an output layer d, the top input gives p^(d−1) times the j-th translated-power convolution on the matched children. Each parent with nonzero reciprocal mass at depth d−1 charges at least c marks in its matched output block: lower inputs are constant on that block, and a nonzero lower digit can only increase the charge to p. Distinct parents charge disjoint blocks. Projecting the active reciprocal masses to the root ranks the prescribed word, so each layer alone costs at least q. Also the leading coefficient of the normalized child polynomial is a nonzero multiple of the opposing parent’s reciprocal mass.

The upper bound is [Ramanujan’s top-only construction](https://github.com/eliottcassidy2000/math/blob/bfc394b0908f6a07d8f43db9954cb4ad997df29f/research/ramanujan_angular_terminal_top_only_joint_spill_optimum.md): one path per root of a shortest decomposition, with only the last output layer using exact interpolation. Projection from a higher reciprocal depth preserves the previous response. The j=1 case follows directly from the one-layer lower bound (a=q). For j≥2, δ≤c implies ρ≤c and c≤p−2.

Induct from D=2, whose exact value is q. Suppose a lift through D≥3 costs at most (D−2)a+q−1. The preceding prefix bound gives s_D≤a−1=q+δ−1. An extra active reciprocal parent costs c>δ−1, so layer D sees exactly ρ active parents, one per active root. The same is true at each of their earlier depth projections, because those ρ distinct roots exhaust the active parents. Consequently a normalized earlier top-only child polynomial comes from a single translated power in each of its active blocks.

## Terminal step: a nonzero lower digit would fill too many whole blocks

At layer D write the lower-input part by separating its deepest term, p^(D−2)F_(D−1)(w_(b−1)), from terms constant on every depth-(D−2) parent. If the lower part is nonzero modulo p^(D−1) on any depth-(D−1) block, that block is full, because the top contribution is divisible by p^(D−1) and the lower part is constant along the p output children. Such a full block uses at least one site beyond the independent q budget (j when active and p otherwise). Thus at most δ−1 blocks can be full for this reason.

Terms below the deepest lower one must vanish modulo p^(D−2): otherwise all p sibling blocks at some depth-(D−2) node would be full, contradicting δ−1<p. Divide the lower part by p^(D−2). Modulo p it is a degree-at-most-j polynomial on those p block indices (a constant from shallower terms plus the angular term). If nonzero anywhere, it is nonzero on at least c indices, contradicting δ−1<c. Therefore y_D is divisible by p^(D−1). Comparing the leading coefficient of that identically zero polynomial also shows that the pushed-down masses of w_(b−1) at depth D−2 are divisible by p.

## Backward steps use many inactive blocks, not just one

For D−1≥d≥3, assume each already processed later preterminal layer costs at least a. Subtract them, the terminal lower bound q, and the exact prefix lower bound (d−3)a+q through d−1 from the putative budget. This gives s_d≤q+2δ−1.

The deepest lower-input term is p^(d−2)F_(d−1)(w_(b−1)). Its input masses at depth d−1 are divisible by p by projecting the depth-(D−2) divisibility. All remaining lower terms are constant on depth-(d−2) fibers, each with p² output marks. They must be zero below p^(d−1), otherwise a full p²-site fiber would be occupied despite q+2δ−1≤c²+2c−1<p². Now divide the lower part by p^(d−1) and reduce modulo p. It is a polynomial of degree at most j on the p child blocks of any depth-(d−2) parent.

If this polynomial is nonzero it hits at least c child blocks. At most one of them has an active reciprocal path, so at least c−1 hit *inactive* blocks. Each such block costs all p marks, in addition to the independent q on active blocks. This is impossible: p(c−1)>2δ−1 for p≥5,c≥2 and δ≤c. Hence the lower portion vanishes to this precision, and the single-path, top term forces s_d≥a. At the first backward step d=D−1, the same leading-coefficient test forces the depth-(D−3) masses of w_(b−1) to be divisible by p², since we are now applying F_(D−2) to the earlier divisible masses after division by p. This persists on projection to the roots.

At d=2 for D≥4, the sole lower term is F₁(w_(b−1)), which vanishes modulo p² by this root divisibility. Thus s₂≥a. When D=3 there was no backward step: the terminal test still gives divisibility by p of those root totals. After division by p, their contribution to layer two is a degree-j projective word, constant on each root fiber. If nonzero it is supported at least p+1−j=c+1 roots and therefore hits an inactive root, costing p extra marks beyond q; this is greater than δ−1. Otherwise the top-only word costs a. In both cases the supposed budget is impossible.

[Replay](heraclitus_scalar_angular_cubic_unrestricted_spill_all_depths_20261215.js) checks the budget inequalities and exact terminal interpolation through a sample of 181 parameter triples, including the p=7 and p=11 cubic local witnesses. It is not a scan over all possible reciprocal inputs; the backward counting proof handles those.
