# The finite distinct-pencil delay has leading coefficient D²/4

The [finite integer onset gap](https://github.com/eliottcassidy2000/math/blob/45874f5528a5195e1e79712a86a188d6656c3966/05-knowledge/results/riemann_collective_shear_onset_integer_bank_square_penalty_20261211.md) shows that k distinct unit-slope reads at offsets 0,D,…,(k−1)D need slack DT²−n of order k²T, unlike the continuous Haar onset. A sharp balanced construction now gives its leading coefficient, with **bounded**, not linear, uncertainty in the bank length.

Set s=k−1≥1 and fix D≥2. For each integer T take the infimum of (DT²−n)/T over actual composite-or-prime banks with all shifted slopes units and k distinct pencils of width ≤T; an empty infimum is +∞. Let C_(D,s) be its liminf as T→∞. Then

    C_(D,s) = D² s²/4 + O_D(1).

More precisely put M=max_(integer 0≤r≤s) [D r(s−r)−2r]. The lower bound is DM+Ds−1, and an explicit all-unit progression attains this to within O_D(1). For all sufficiently large s, asymptotically optimal integer pencil frames have horizontal step one, not a larger step.

## Optimize the endpoints, not just the curvature

Along a near-optimal sequence the previous determinant argument makes unsheared vectors an arithmetic progression. Reverse the bank and reflect y if necessary so horizontal coordinates increase. Starting at the largest horizontal site X=T−a and reading backwards at r, write x_r=X−rδ with integer δ≥1. The sheared ordinate is

    q_r=q₀+r t−Dδ r(s−r),

where t is the secant slope of the sheared endpoint ordinates. Put h=t−Dδ(s−1), so q₁=q₀+h. The adjacent determinant is exactly

    n=D X(X−δ)+Xh+δ q₀.

At fixed D,s and bounded (DT²−n)/T, all a,δ,|h|,|q₀| stay bounded by the earlier deficit bound. Thus the normalized slack is 2Da+Dsδ−t+o(1).

The two upper endpoint bounds are q₀≤a and q₀+s t≤a+sδ. Combining these with the lower bound q_r≥−a−rδ gives

    2a ≥ δ[D r(s−r)−2r] + Π_r(t−δ),

where Π_r(u)=−r u if u≤0 and (s−r)u if u≥0. Take r attaining M, with r<s. Then D Π_r(u)−u≥0 on both sides, so the objective satisfies

    2Da+Dsδ−t ≥ δ(DM+Ds−1).

The least real solution would take t=δ, q₀=a and 2a=δM. Completing the square in r gives DM+Ds−1=D²s²/4−D² dist(s/2−1/D,Z)². In particular the rounding loss in this lower bound is at most D²/4.

## An all-unit integer construction near that real solution

Take δ=t=1, h=1−D(s−1), and an odd integer a≥ceil(M/2) such that

    q_r=a+r−D r(s−r) ≠0    for all integer r=0,…,s.

One can choose a=ceil(M/2)+O_D(1). For large s the forbidden values of a in a bounded interval around M/2 occur at most once on each monotone branch of D r(s−r)−r: there the distance to the vertex is of order s and adjacent values are Ω_D(s) apart. Three nearby odd candidates suffice. The finitely many small s can be handled by enlarging the fixed D-dependent bound. The quadratic inequalities are satisfied by construction.

For variable X take n=D X(X−1)+Xh+a and T=X+a, and set the initial slope m=−D(X+s−1)−h modulo n. The arrays x_r=X−r and q_r above come from the determinant-n basis of the previous argument and have every width ≤T. At address j=s−r the negative of the shifted slope is M_r(X)=D(X+r−1)+h. The identity

    n=(X−r) M_r(X)+q_r

reduces coprimality to the finitely many primes dividing the nonzero q_r. For p|D, M_r≡h≡1 mod p always. Otherwise q_r is quadratic with nonzero leading coefficient modulo p, and for each of its at most two root indices r mod p there is only one forbidden residue of X. For p≥3 these exclusions do not exhaust the residues. At p=2 with D odd, q_r≡a+h r; since a is odd it has at most one root. Thus CRT picks infinitely many X for which every slope is a unit.

For these X the normalized slack tends to 2Da+Ds−1=DM+Ds−1+O_D(1). This proves the claim in the stated order of limits (T first). It also shows why the earlier O(s) linear term is artificial: the optimal secant slope aligns with the growing horizontal budget, and the two linear charges cancel. I checked 120 exact BigInt CRT constructions for D=2,…,7 and s=1,…,20.
