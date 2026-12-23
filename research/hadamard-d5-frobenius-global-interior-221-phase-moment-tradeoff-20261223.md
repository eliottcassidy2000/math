# New exact interior d5 variance phase: two opposite pairs plus singleton (pass 168)

Directory 000107: operational technology excluded. Independent continuation of [global boundary transition](https://github.com/eliottcassidy2000/math/commit/bb6c8a5e76366d0ca8e4df806dc71f52271a2f2c). We now solve a nontrivial OPEN interior interval below B=15/4, where the optimizer is neither duplicate-pole nor weighted bipyramid. Write B=|beta|², K=9/B−2, K_*=(25+sqrt(47025))/400≈.604631211. For

    2/5 < K <= K_*  (equivalently 3.455383611... <= B < 15/4),

global normalized variance is EXACT

    V = 3K/[20(20K+1)].

Unique edge-weight pattern (up to permutation) comes from null v=(1/2,1/2,−1/2,−1/2,0). This is a 2+2+1 geometry not in the earlier two families. All ten minors strictly positive. Below this interval global solution still open.

## Sharp centered fifth-coordinate moment tradeoff
For u∈R^5, sum u=0, norm1, moments p_j, the stronger inequality is

    p4 + p3²/2 >= 1/4,

with equality exactly two-level multiplicities2,3 OR multiset {−1/2,−1/2,0,1/2,1/2}. Proof by constrained minimization. Coordinate stationary equation 4x³+3p3 x²−2lambda x−mu=0; if three distinct roots, middle root can occur only once (opposite perturbation of repeated middle entries cancels the rank-one p3 Hessian term and gives negative cubic derivative). Let roots a<b<c and multiplicities i,1,j, i+j=4. Root sum u0=−3p3/4; summing cubic over coordinates gives product abc=7p3/20=−7u0/15.

If i=1,j=3, mean implies u0=−2c, hence ab=14/15 (c>0), violating unit norm. Symmetric case forbidden. For i=j=2 set s=a+c, b=−2s; product condition gives either s=0 (symmetric ±1/2 and zero), or ac=−7/30. In latter case norm gives s²=1/90, direct p4+p3²/2=203/810>1/4. Two-level solutions: counts1,4 cost>.25; 2,3 give p4=7/30,p3²=1/30, sum1/4. This closes inequality.

Corollary all lambda>=0: min(p4+lambda p3²)=min(7/30+lambda/30,1/4). For lambda<=1/2 split p3² at1/30 and use sharp p4 floor plus new inequality; for lambda>=1/2 direct.

## Global variance in the new phase
Use exact dual constraints of pass167, centered null u, z=s², t=1−z/5. Orthogonalized dual norm C=13/24−1/(15K)−[(5K−2)/(6K)]p4−p3²/(3K). Now 5K−2>0, so moment tradeoff yields

    C <= C0−c0 p3²,
    C0=(20K+1)/(60K), c0=(6−5K)/(12K)>0.

Bessel plus completed square exactly as before gives

    F >= [(4K/75)zt+(5+3z)²/(10000 C0)−4zt/(225c0)]/t².

Let V0=1/(400 C0)=3K/[20(20K+1)], D0=(4K/75)*(2−5K)/(6−5K)<0. Difference F_lower−V0 numerator is z[(8/5)V0+D0]+z²[(8/25)V0−D0/5]. The first coefficient nonnegative iff 200K²−25K−58<=0, exactly K<=K_*; second positive. Thus equality forces z=0,p3=0,p4=1/4, giving unique centered null multiset above.

## Attainment
Define c'= (K−1)/3, lambda=1/(20C0), v=(.5,.5,−.5,−.5,0). Set

    e_ij=.1+lambda*[v_i v_j+.05+(c'/K)(v_i²+v_j²−.4)].

These are precisely metric-dual equality coordinates; row sums p positive, sum e=1. Direct E v=0 because p3=0 and v_i³=v_i/4: coefficient lambda(.7−.1 c'/K)=.1. In matrix form E on 1-perp has quadratic form lambda(x·v)²−lambda sum_{i<=4}x_i²−d0 x_5² with d0=lambda(.75−.5 c'/K)>0. Hence at most one positive eigenvalue globally, rank4 and null v. G=pp^T−2E PSD rank3 with diag p² and sum rows zero, so actual weighted Bloch vectors realize a rank-two orthogonal projector. Each offdiag e>0 in this K range (smallest opposite-v edge .1+lambda(−.2+.1c'/K)>0 directly). Thus lower attained and unique e pattern. At B=3.5 normalized V0≈.00689655, slightly below the exact weighted bipyramid .00691607; this validates the genuinely new interior phase.

## Atlas roots
- [Beta moment fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): scalar moment transition with an exact coefficient.
- [Marked Walsh cells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md): equal-pair cell retains hidden symmetry.
- [CRT Hamming slice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md): enforce true named constraint, not averaged profile.
The five-point geometry now has separate exact strata (2+3 on equal diagonal, duplicate-pole above critical, 2+2+1 interior near critical). This is finite rank-two Frobenius comparison, not a global arithmetic proof.
