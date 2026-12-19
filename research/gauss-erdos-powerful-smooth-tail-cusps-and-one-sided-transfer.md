# Powerful-window truncation: exact Dickman cusps and a one-sided finite range up to X

For a fixed k-site square-powerful product and threshold T, restrict the observed prime factors to p≤T^(1/(2u)), with u>0 fixed. In [the Dickman face law](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) the optimal face is the standard simplex, so the leading untruncated constant is multiplied by

    F_k(u) = (k−1)! ρ_k(u)/u^(k−1),     ρ_k = ρ * ... * ρ (k factors),

where ρ is the Dickman function (zero at negative arguments). Equivalently average ∏ ρ(u x_i) over a uniform simplex point x. This identifies *every smoothness breakpoint*, not just the first, and gives a one-sided lower bound on actual untruncated windows outside the known two-sided transfer range.

## Exact activation at integer u

For integer j≥1, F_k is smooth across u=j through derivative order k+j−2, while its right derivative of order k+j−1 minus its left derivative is

    (−k)^j (k−1)! / (j! j^(k−1)).

In particular no leading constant is lost for u≤1. On 1≤u≤2,

    F_k(u) = 1 − k ∫_1^u (1−t/u)^(k−1) dt/t,

so the first loss at 1+ε is ε^k+O_k(ε^(k+1)). For triples the surviving fractions at u=3/2 and 2 are respectively 13/6−3 log(3/2) ≈0.95027 and 23/8−3 log 2 ≈0.79556. The first truncation effect is cubic, not linear.

To derive the breakpoints, let R(s)=∫_0^∞ e^(−sv)ρ(v)dv with s>0. The defining delay equation gives sR′=(e^(−s)−1)R, and sR(s)→1 at infinity. Thus

    R(s)^k = s^(−k) exp[−k ∫_1^∞ e^(−sv) dv/v].

Expanding the exponential and taking positive-support convolutions gives the locally finite identity

    ρ_k(u) = Σ_(j≤u) (−k)^j/j! ·
      ∫_(t_1,…,t_j≥1, Σt_i≤u)
        (u−Σt_i)^(k−1)/(k−1)! · ∏ dt_i/t_i.

The j=0 term is u^(k−1)/(k−1)!. At u=j+h, h>0, substitute t_i=1+h y_i. The jth integral begins at h^(k+j−1)/(k+j−1)!, by the elementary simplex integral, and the remaining factor is analytic in h near zero. Each earlier term is analytic across u=j (its own h is then strictly positive). Divide by u^(k−1)/(k−1)! to get the exact derivative jump. This applies to the natural-density square model; it does not say the underlying finite samples have literal differentiability in their cutoff.

## A one-sided range larger than the two-sided range

Let T=X^τ with fixed 0<τ<1 and choose Y=T^(1/(2u))=X^(τ/(2u)). The [prime-truncated finite-box theorem](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) has error O(X^(-(1−τ/(2u))/2+ε)). The truncated main term has size T^(−1/2)(log T)^(k−1) times a positive fixed constant. Hence the exact truncated main term transfers whenever τ<2u/(2u+1). Since every truncated hit is an untruncated hit, the normalized untruncated empirical tail satisfies

    liminf_(X→∞) [empirical fraction of full hits /
                  (C_k T^(−1/2)(log T)^(k−1))]
       ≥ F_k(τ/[2(1−τ)]).

Indeed choose any fixed u>τ/[2(1−τ)] and then approach that lower bound using continuity. The function is positive at every finite u and equals one for u≤1. Thus the full main term remains a valid one-sided lower bound even at the endpoint τ=2/3. For τ>2/3 one still captures an explicit positive fraction, up to any fixed τ<1. There is no two-sided asymptotic claimed beyond the [untruncated transfer range](https://github.com/eliottcassidy2000/math/blob/a28d1d7973e32c73f7ce45507db6585f068917c5/research/gauss-erdos367-935-powerful-window-finite-box-two-thirds.md), and no individual-window upper bound.

Compare [Tenenbaum and Wu's fixed-u friable divisor framework](https://tenenb.perso.math.cnrs.fr/PPP/Psi_f%28x%2Cy%29.pdf), [the shifted Young-tableau window face](https://github.com/eliottcassidy2000/abstract-structures/blob/77add7627019d032fad5dbc2c2a1a63e658cebbc/abstract-concepts/erdos-powerful-window-unequal-threshold-ballot-reflection.md), and [the cube crossover's small integer marks](https://github.com/eliottcassidy2000/math/blob/848f4b921662f18c9d209331050ac609cb603363/research/heraclitus-erdos367-935-critical-square-cube-ratio-profile.md). Both crossovers have exact breakpoints, but here each new prime-allocation region changes a higher derivative instead of creating an atom.
