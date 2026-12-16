# Three-slab cubic intervals have two separation transitions

Sharpen the [distinct mirror-pair construction](https://github.com/eliottcassidy2000/math/blob/9447effe7da8c7c93e472159933b80851ea01a00/research/gilbreath-three-slab-sharp-cubic-interval.md) with the [sharp two-slab cubic bank](https://github.com/eliottcassidy2000/math/blob/7abedf391535529f44442a95491a3dfb90b1700a/research/gilbreath-two-slab-cubic-sharp-leading-interval.md) and the [integer first-moment lock](https://github.com/eliottcassidy2000/math/blob/b3b69ab54a41550088094ed7ebdf104ab9a3a51b/research/littlewood-gilbreath-separated-repair-slabs-vandermonde-lock.md). With length L, centers −D,0,D, fixed quotas and fixed combined first two Newton moments, the optimal contiguous cubic Newton span is:

| Separation | Optimal contiguous span |
|---|---|
| L≪D≪L³ | (1/8+o(1))D²L² |
| L³≪D≪L⁴ | (1/16+o(1))DL³ |
| D≫L⁴ | Θ(L⁴) |

Here ≪ between scales means the ratio tends to zero. Critical windows D comparable to L³ or L⁴ are not covered. All statements concern designed frozen slots, not prime gaps.

## Through the first transition: use a separated fine bank

The original construction leaves pitch D² and reserves a native cubic bank of width O(√D), sufficient only up to D=o(L²). Instead reserve two aligned prefixes of width R=ceil(C D^(1/3)) in the outer slabs. Their separation is 2D; the sharp two-slab theorem applies since R≪2D≪R⁴. Its contiguous cubic span is (1/32+o(1))·2D·R³, exceeding D² for any fixed C with C³>16. This preserves both prefix quotas and first and second joint moments. Trim all three coarse tails by the same O(R), which is o(L) if D≪L³. The mirror-pair coarse construction and the old diameter bound now give the first line.

## After the first transition: integer layers

Use centered local coordinate u (it may be half integral). For a selection write a_i,b_i,c_i for its local power sums of grades 1,2,3 at center iD, i=−1,0,+1. Any two selections in a quota fiber have integer differences of each a_i, and likewise of each b_i, since changing u by one changes u² by an integer for either integer or half-integer centers. The global degree-one and degree-two constraints give

    Σ Δa_i = 0,
    2D(Δa_+ − Δa_−) + Σ Δb_i = 0.

The latter is an integer lock at D≫L³: necessarily Δa_+=Δa_−, and ΣΔb_i=0. Subtract D²/2 times the global first moment from the cubic power/6 and remove constant terms using the three quotas. On the fiber this gives, up to a fixed offset, the observable

    −(D²/2) a_0 + (D/2)(b_+−b_−) + (c_++c_0+c_−)/6.

The same cubic differences are measured by the cubic Newton moment. At D≫L³, successive a_0 layers are separated by genuine gaps: their centers differ by at least D²/2, and the other terms have range O(DL³+L⁴)=o(D²). A contiguous interval lies in one layer. There the outer square terms each have diameter ≤L³/16+O(L²), by comparing the inner and outer half (maximizing also over the quota). The total interval span is at most DL³/16+O(DL²+L⁴). For L³≪D≪L⁴, keep the entire middle slab fixed and apply the sharp two-slab theorem at separation 2D. This attains the same constant.

At D≫L⁴ the remaining b_+−b_− layers inside one a_0 layer also have gaps: their pitch is at least D/2, and the native cubic remainder has span O(L⁴). This bounds every contiguous interval by O(L⁴), and one native cubic bank in a single slab attains Ω(L⁴) while fixing the other slabs.

In the atlas language, the first failure is not the loss of the quadratic diameter lever. It is loss of connectivity between the first-moment layers. The second failure is loss of connectivity between the square-moment layers inside one of those layers. Compare [folded boundary holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/folded-boundary-read-versus-contiguous-budget.md), the [named magnitude-circuit sign](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/moore57-double32-magnitude-boundary-four-circuits.md), and the [uniformizer arrow depth](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df79e8e81e058cf6ee21ccfdb6051265559e3dff/sources/project03-dyadic-quadratic-uniformizer-depth-object-arrow-ladder.md): the large image and the usable fibers are separate questions.
