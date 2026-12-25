# Sharp finite-size surface band on the weighted tournament staircase
2026-12-25. Extends [the physical transitive first-shell spectrum](https://github.com/eliottcassidy2000/each-problem/commit/31faebef5421ea5a83bf4ef0849337b94727fd05), whose symmetrized exceptional edge weight is sqrt(3). Work on two exclusion tokens 0≤u<v≤N−1, N=n−1. Give the edges between separation d=1 and d=2 weight w>0, all others unit. Denote the symmetric adjacency by S_N(w).

**Theorem (fixed boundary strength).** For w>sqrt(2), put r=(w²−1)^−1/2 and Λ=2w²/sqrt(w²−1). For N≥3 and κ=π/[2(N−1)],
    Λ cos κ − 8κ²/[r(1−r)^3] · 1/(N−1)  ≤ ρ(S_N(w)) ≤ Λ cos κ.
In fact the lower-bound constant can be replaced by the smaller 8r/(1−r)^3 in place of 8/[r(1−r)^3] if using the sum below with normalized f2. The displayed safe bound suffices. In particular
    ρ(S_N(w)) = Λ − Λπ²/[8(N−1)²] + O_w(N^−3).
For physical w=sqrt(3) the sharper explicit bound is
    3sqrt(2) cos κ − 8sqrt(2)π²/(N−1)^3 ≤ ρ ≤ 3sqrt(2) cos κ .
For 0<w≤sqrt(2), the limit is 4 instead. Thus contact weight squared 2 is the true localization threshold in this interpolation; the physical weight squared 3 is across it. This is a two-token operator, not a general assertion about tournament feedback shells.

## Separate center and gap without forgetting the physical endpoints
Let d=v−u and s=u+v. The infinite half-plane has d≥1 and s of the corresponding parity, with two possible center steps s±1 between each adjacent gap level. Put t_1=w,t_d=1(d≥2). For w>sqrt(2), the positive transverse solution is
    f_2=1, f_1=w·2/Λ, f_d=r^(d−2) (d≥2).
The half-line recurrence is Λ f_d=2t_(d−1)f_(d−1)+2t_d f_(d+1), with only its second term at d=1. Indeed Λ=2(r+r^−1)=2w²r, and the two first rows follow from these identities. The solution decays exactly because r<1.

Modulate by the actual center coordinate:
    g(u,v)=f_d sin(κ s).
Every state has 1≤s≤2N−3, so g>0. For the unrestricted half-plane, summing the two center shifts multiplies each transverse term by cosκ, hence S_infinite g=Λ cosκ g. The only deleted finite moves are u=0→−1 or v=N−1→N. The sine is nonnegative on their ghost center coordinates (d−1 or 2N−1−d, lying in [0,2N−2]); their f factors are positive. Therefore S_N g≤Λ cosκ g pointwise and the positive vector comparison proves the upper bound. This step would fail if one treated an unordered gap class as a state at the edge.

For the Rayleigh lower bound, the same identity yields
    Λ cosκ − <g,S_N g>/||g||²
       = [2 Σ_(d=1)^(N−1) t_d f_d f_(d+1) sin(κd)sin(κ(d−1))] / ||g||².
Indeed the two endpoints are symmetric, and each missing move enlarges the gap. The d=1 term is zero. The denominator is at least the norm on d=2, exactly (N−1)/2 by the ordinary finite sine sum at s=2u+2, u=0..N−3. Hence the error is at most
    4 κ²/(N−1) Σ_(d≥2) d(d−1) r^(2d−3)
      = 8 κ² r/[(N−1)(1−r²)^3].
This is an even tighter expression than the safe displayed general constant. For physical w=sqrt(3), r=1/sqrt(2), the sum is 8sqrt(2), giving 32sqrt(2)κ²/(N−1)=8sqrt(2)π²/(N−1)^3. The finite loss is thus only third order after the exact quantized center frequency. Expanding cosκ gives the leading second-order term with no appeal to an approximate eigenvector norm estimate.

For w=sqrt(2), r=1 and the same positive transverse recurrence gives Λ=4 (not square-summable). The comparison yields limsup≤4. For w below, monotonicity of the nonnegative adjacency gives the same upper bound. A long rectangular patch away from d=1 has all unit weights and a product sine test whose Rayleigh quotient tends to4, giving liminf≥4. No assertion of the supercritical n^−3 remainder at critical w is made: its constant really diverges as r↑1.

## Dictionary
The [signed exterior contact proof](https://github.com/eliottcassidy2000/math/blob/ecfc77f7add86c41fa4b2141fbd5d831ed5ddfcd/05-knowledge/results/harmonic_uniform_arity_signed_spectrum_exterior_balance_20261210.md) retains the two ordered coordinates before reflection; the [first-shell weighted theorem](https://github.com/eliottcassidy2000/each-problem/commit/31faebef5421ea5a83bf4ef0849337b94727fd05) produces the literal sqrt(3) contact seam. The endpoint sine now prices the length of the boundary despite its exponentially decaying transverse width. Compare [the exact terminal reserve seam](https://github.com/eliottcassidy2000/math/commit/c0170b6412a48eaceeaeb315ee5fec1c5e0338c2) and [the sparse near-extreme binary collar](https://github.com/eliottcassidy2000/math/blob/ecfc77f7add86c41fa4b2141fbd5d831ed5ddfcd/research/gilbreath-binary-collar-second-shell-powers-of-two.md): each retains a physical endpoint before estimating a boundary correction, but this spectral result does not prove Gilbreath or Collatz. The critical joint limit w²−2→0 as N grows requires a different analysis; the diverging constant explicitly locates that missing regime.
