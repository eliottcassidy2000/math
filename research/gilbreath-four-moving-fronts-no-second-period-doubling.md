# Four Gilbreath fronts cannot double the period twice

In the [moving zero-corridor system](https://github.com/eliottcassidy2000/math/blob/9a350a4ec521c9dcee29314cfeada761903298a1/research/gilbreath-many-moving-fronts-dyadic-periods.md), the general nonexpansive bound permits period four at width four. The true maximum is **2**. Consequently at every width w≥4 the period divides **2^(w−3)**. Published witnesses attain the sharpened bound at widths 4,5,6,7,8.

Let the first two eventually fixed heights be a,b. If a>0 then b∈[0,a], since its update is x↦||x−a|−a|. If a=0 the second is fixed at any b but the third has this same one-height update with b in place of a and becomes fixed. If the third height is fixed in either case, the fourth is an autonomous nonexpansive map on a bounded integer interval and its period divides two.

Otherwise the third height has two-cycle u<v. Its update x↦||x−b|−(a−b)| must be the reflection u+v−x on all of [u,v] by the two endpoint Lipschitz inequalities. Its decreasing pieces yield two possibilities:

- b<a/2, with b≤u<v and u+v=a.
- b>a/2, with 0≤u<v≤b and u+v=2b−a≤b.

At b=a/2 neither decreasing piece can carry a nontrivial cycle. For a third height y, the fourth update is f_y(x)=||x−y|−|y−b||≤|x−b|. If b>0, it enters [0,b] since every step starting above b loses at least b, and [0,b] is invariant.

In the first case f_u and f_v are both x↦b−x on [0,b], so the two-step return is the identity. If b=0 instead, the bound makes the fourth height nonincreasing, hence eventually constant.

In the second case put z=b−v≥u and δ=z−u≥0. Direct substitution on [0,b] gives F=f_v∘f_u:

    x≤u−δ:      F(x)=x+2δ
    u−δ≤x≤u:    F(x)=2u−x
    u≤x≤z:      F(x)=x
    z≤x≤b:      F(x)=|2z−x|.

Empty pieces are ignored. The only decreasing stretches have reflection centers u and z respectively, each at an endpoint of its decreasing stretch. No interval of decrease can straddle its center. When δ=0 the first decreasing stretch disappears. Thus this nonexpansive return map has no two-cycle and its only eventual cycles are fixed. The fourth front never adds a doubling. Thereafter the one-coordinate return map can at most double when adding each further front, proving the asserted divisibility. The bound applies to the zero-corridor model, not to the leading prime wall.
