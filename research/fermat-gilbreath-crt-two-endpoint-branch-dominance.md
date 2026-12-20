# Two endpoints certify CRT branch dominance against every shared tail

The [effective finite optimizer roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md) and [linear entrance window](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md) reduce the CRT crossover to finite prefix comparisons. Here is an independent *sufficient* elimination rule: compare all shared continuations without ever looking up a next prime. It retains the three product channels rather than only their signed score. It need not eliminate every loser or decide every tie.

## The sharp relaxed suffix wedge

For ordinary tail weights 0 ≤ x < 1/4 and generalized diffuse mass d ≥ 0, write T_j = exp(−jd)∏(1−jx) for j=1,2,4. All applications have bounded mass and positive factors, so these products converge and T_1>0. Set R=T_2/T_1 and H=T_4/T_1. Then

    3R−2 ≤ H ≤ R³.

Indeed a single weight gives a pair (1−y,1−3y) with y=x/(1−x)∈[0,1/3). The upper bound follows from 1−3y≤(1−y)³, and the diffuse component is exactly (e^(−d),e^(−3d)). To prove the lower bound under multiplication, the region v≥3u−2 inside the positive unit square is multiplicatively closed: if either right-hand side is negative then 3u_1u_2−2≤0; otherwise their product differs from 3u_1u_2−2 by 6(1−u_1)(1−u_2)≥0. Pass to a limit for countably many weights.

For each R in (2/3,1], the bottom is attained by one *fractional* slot x=(1−R)/(2−R), and the top by purely diffuse mass d=−log R. This is sharp when the suffix is constrained only by its R, not when the total mass or genuine prime membership is independently prescribed.

If ordinary weights are ≤h<1/4 and total suffix mass (ordinary plus diffuse) is m∈[ℓ,u], then

    max(0,1−u/(1−h)) ≤ R ≤ 1/(1+ℓ).

The lower bound uses y≤x/(1−h), exp(−d)≥1−d and the product union bound; the upper uses 1−y≤exp(−x) and exp(ℓ)≥1+ℓ. Both bounds are rational when h,ℓ,u are. If any ordinary or diffuse mass is positive, R<1 even when the supplied envelope uses ℓ=0.

## Eliminate at equal mass, not equal depth

Take two admissible prefixes A, B through one common cutoff and containing the mandatory prefix. Let their masses be S_A≤S_B and product channels P_A,j and P_B,j. Pad A with diffuse mass δ=S_B−S_A, so both use identical total mass after any shared suffix above that cutoff. Write Δ_j=e^(−jδ)P_A,j−P_B,j. The score of the padded A continuation minus the B score, divided by T_1, is

    F(R,H)=a−bR+cH,   a=4Δ_1, b=4Δ_2, c=Δ_4.

For a certified interval R∈[L,U], put

    g(r) = a−br+c(3r−2)   when c≥0,
    g(r) = a−br+cr³       when c<0.

Then F≥g(R)≥min(g(L),g(U)): in the first case g is affine; in the second g is concave on [0,1]. Two endpoint tests certify strict domination for every suffix if both are positive. More generally one positive endpoint suffices for interior R if the other is zero. If δ=0 all tests have exact rational arithmetic. Otherwise strict inequalities can be certified by rational exponential intervals (try both wedge bounds conservatively if the sign of c is not resolved). For intervals contained in (2/3,1], this lower test is sharp on the R-only fractional/diffuse relaxation: at each endpoint choose the appropriate edge of the wedge.

If B were a global optimum at the actual crossover, the [compactification theorem](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) gives it score zero. A strict positive padded A score at the same total mass contradicts that theorem's generalized optimality, even though the padding need not be a prime set. In fact for δ>0, weak dominance at the true suffix also suffices: a positive score is impossible and a zero-score generalized maximizer cannot have diffuse mass. The cutoff must be common so every genuine prime in the transplanted suffix is still unused under A. This does not require that A itself be on the greedy roster.

## Loss of the scalar read, and replay

As a coefficient-level example (not asserted to come from actual prefixes), take (a,b,c)=(2,1,−1). The two empty-tail scores agree. For every nonempty tail F≥2−R−R³>0. Thus a tie of the one scalar read at a prefix need not even nearly imply a tie of branch behaviors. On the other hand identical product channels at equal mass and the same available-prime cutoff are exactly future-score equivalent: they give the same complete continuation problem. The wedge is between that strong sufficient equality and comparing two computed real tail sums.

Exact integer sanity check: pick each of four y-numerators independently from {0,1,2,3,5,8,13,21,34} at denominator D=256. If r=∏(D−y_num), s=∏(D−3y_num), d=D⁴, verify s≥3r−2d and sd²≤r³. All 6,561 rows pass; the proof is the multiplicative closure and the sign test, not enumeration.

Next: apply the two-direction endpoint test and rational score caps to an actually enumerated sub-roster, and report the incomparable branches instead of treating numerical near-equality as a tie. This concerns a fixed-carrier CRT model, not actual consecutive-prime attainment or Gilbreath’s conjecture.
