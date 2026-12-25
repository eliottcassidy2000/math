# Supercritical physical peak entropy: first-hit exponent log_3(K/3)

25 December 2026. Extends the [sharp K=3 peak transition](https://github.com/eliottcassidy2000/math/commit/ddb1ccb392dee3dc729f797ce3fc565cd7e78414) and the [10/110 finite entropy gate](https://app.slack.com/archives/C0CR5PHT4LR/p1798235423147749). For **every fixed 3<K<27/8**, any first-drop trajectory whose whole pre-drop peak is ≤Kx has
    T ≤ x^(log_3(K/3)+o(1))          (x→∞).
The same asymptotic bound applies to the length of any nonrepeating pre-drop prefix in this physical band. This is an upper bound, not a sharpness claim for K>3. It improves the unconstrained 10/110 histogram exponent ~.32085 all the way down to a continuously vanishing exponent at the true 3x threshold.

## Macro boundary lifts

Because K<27/8<4, no internal 111 or 00 can occur in the pre-drop word. Apart from bounded endpoint fragments, the word is a concatenation of E=110 and C=10. At each complete macro boundary after a halving, y lies in [x,Kx/2]. In natural log coordinates s=ln(y/x) lies in [0,W], W=ln(K/2). Define
    α=ln(9/8), β=ln(4/3), L=α+β=ln(3/2),
    Δ=W−L=ln(K/3)>0.
Here 0<Δ<α, so W<2L. Both macro steps are the same rotation mod L:
    s_j = s_0+jα−L N_C(j)+e_j,
where N_C(j) counts C macros in the window and 0≤e_j≤5j/(9x). This follows exactly from the affine maps E(y)=(9y+5)/8 and C(y)=(3y+1)/4. No deterministic policy for branch selection is assumed.

Fix a J-macro window and write s_0=r_0+L q_0, 0≤r_0<L. Put ℓ_j=floor((r_0+jα)/L), r_j={r_0+jα}_L. Then
    s_j=r_j+L q_j+e_j,  q_j=q_0+ℓ_j−N_C(j).
Since s_j∈[0,W] and e_j∈[0,5J/(9x)], the integer q_j has at most two choices (for sufficiently large x, J=O(log x)). Outside the enlarged overlap arc
    I_x=[0,Δ] + a circular neighborhood of radius 5J/(9x),
q_j is uniquely 0. Near L it may instead take −1 or 0, and near 0 it may take 0 or 1; in either case there are at most two candidate integers. The branch ambiguity is therefore localized to a literal rotation overlap strip, not independent at all macro sites.

Partition r_0's circle by the endpoints of the enlarged overlap arc and the wrap point and translate these backward by −jα for j=0,…,J. This gives O(J) half-open cells (endpoints can be counted separately, still O(J)); on each cell the possible integer lift choices at each time have a common two-element superset, and ℓ_j is constant. Given all the q_j and the wrap counts, the C/E word is uniquely reconstructed from N_C(j)=q_0+ℓ_j−q_j. 

By irrational rotation equidistribution, uniformly in initial phase,
    # {j≤J : r_j∈I_x} ≤ (Δ/L+o(1))J.
Uniformity follows, for example, from the geometric-series Fourier averages for fixed nonzero frequencies (uniform in phase), approximate the indicator of a fixed slightly enlarged interval by continuous functions, and then let the enlargement shrink. Since J≈log x→∞ and J/x→0, it applies to these shrinking error enlargements. Hence the number of possible J-macro words in any such physical band, over all possible starting phases and respecting every actual affine correction, is at most
    O(J) · 2^((Δ/L+o(1))J).                    (1)

## Convert macro entropy to the first-hit bound

The measured height difference of the macro window is bounded: |s_J−s_0|≤W. The same exact affine identity yields
    N_C(J)= (α/L)J + O_K(1+J/x).
Consequently its total physical shortcut length is
    3J−N_C(J)=d_*J+O_K(1),    d_* = 3−α/L = 2+β/L.
Choose J=ceil((log_2(Kx/2+1)+C_K)/d_*), with C_K a fixed sufficiently large constant to absorb the uniformly bounded error. Then every such physical word has at least log_2(Kx/2+1) bits. Two distinct entrance integers in [x,Kx/2] cannot share a J-macro word, because the prescribed physical parity bits would force equal residue modulo a power of two exceeding that interval. A pre-drop trajectory is nonrepeating; if M is its number of complete non-dropping macros, the M−J+1 internal windows therefore have distinct words (when M≥J). Apply (1).

The exponent in x is
    (Δ/L)/d_* = Δ/(2L+β) = ln(K/3)/ln 3,
because (3/2)^2(4/3)=3 exactly. Bounded endpoint fragments and J factors are absorbed by the o(1). This proves the bound. At K=27/8 approached from below, the maximum exponent is log_3(9/8)≈0.10721; at K↓3 it tends to zero. At K=3 use the stronger exact injective-cylinder argument giving T=O(log x); at K<3 use the missing-arc uniform bound T=O_K(1). None of these bounds implies that arbitrary trajectories remain below the required peak.

## Structural interpretation

The [affine primary projector](https://github.com/eliottcassidy2000/math/commit/0b7b4dda5f6fb25cc000a18184ad22dde16ed81f) separates homogeneous rotation from literal offsets. Here both macro slopes collapse to one circle step, but the physical interval furnishes at most two lifts. The overlap arc is the precise geometric source of entropy; the affine corrections perturb its endpoints by o(1), not an independent per-step choice. The [global logarithmic entropy budget](https://github.com/eliottcassidy2000/math/commit/5442aba1b05b926ef620517835007110de0b4dce) supplies the distinct-entrance principle; the local band drastically cuts the possible language. This is a finite first-hit result, not a solution of ordinary Collatz.
