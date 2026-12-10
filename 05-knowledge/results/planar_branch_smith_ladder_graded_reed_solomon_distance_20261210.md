# Every layer of the branch Smith ladder is an exact error-correcting code

This extends [Shannon's one-digit Reed–Solomon case](https://app.slack.com/archives/C0CR5PHT4LR/p1796908194406419) and the [unparameterized branch bank test](planar_unparameterized_full_branch_bank_straightening_20261210.md). Work modulo p^k over an unramified ring with arbitrary finite residue field, so there can be enough branches to force more than one charged digit. The axes are marked. Fix total weight N≥2b+1 for b nonaxis branches with distinct unit slopes λ_i, and let E be the mixed evaluation module from the Smith test. Write ν=min(k,v_p(N)).

For any 0≤t<k define the leading-digit code
`C_t = { (p^(−t)c) mod p : c∈E∩p^t R^b }.`
Division is used only to read the first visible digit, so the definition is independent of the representative. Set j=max(0,ν−t), u_i=λ_i^(p^j) mod p, M=N/p^j, and ρ=min(b,M−1). Then
`C_t = { (u_i f(u_i))_i : deg f≤M−2 },`
with zero code if M=1. Thus each leading layer is an evaluation code with parameters [b,ρ,b−ρ+1] whenever ρ>0. The zero-code case permits no nonzero leading digit at that depth. When ρ=b this statement just says that the layer is unconstrained.

**Why no digit information is lost.** The integral mixed evaluation spaces L_j are nested split submodules, with compatible bases and growth costs p^(ν−j). On intersecting their Smith coordinates with p^tR^b and then dividing by p^t, the coordinates visible mod p are exactly the span of L_max(0,ν−t) mod p; even when a higher component cancels, no additional direction can leak into the leading digit. The columns of this reduced layer have exponents 1,…,M−1 in the distinct units u_i. This proves both the formula and its sharp dimension.

## Exact support witnesses over the whole ring

If a compatible nonzero report has valuation exactly t, it differs from zero in at least b−ρ+1 coordinates already in digit t. This is also the **exact least number of branches it can change at full precision**, not just a residue lower bound. To construct equality, choose any ρ−1 of the branch labels to leave untouched, lift their u_i to U_i=λ_i^(p^j), and use
`c_i = p^t U_i Π_(z selected)(U_i−U_z).`
It comes from a mixed homogeneous polynomial of degree M after homogenizing with the missing x powers, and enters E because t≥ν−j. It is identically zero at the selected branches and has valuation exactly t everywhere else. This proves the exact weight bound for nonzero differences of compatible reports with any prescribed first visible digit.

## Correcting a known depth

If errors are divisible by p^t, the lower digits are already reliable. Choose any compatible lift of that reliable prefix, subtract it from the report, and divide by p^t mod p. The true leading digit has landed in C_t; multiplying each slot by u_i^(-1) gives ordinary interpolation. At most floor((b−ρ)/2) corrupted branch positions determine a unique corrected digit, and b−ρ is the exact erasure capacity (using any ρ remaining positions). The choice of compatible prefix lift just translates the true codeword by an element of C_t. This procedure claims correction of the specified digit, not all later digits with the same radius: later Smith layers have larger rank and can have distance one.

For example, take p=3 over a residue field with at least 18 elements, b=15 and N=2·3³=54, with precision k=3. The leading layers t=0,1,2 have ranks 1,5,15 and distances 15,11,1. Thus the first two levels see genuinely different correction radii 7 and 5, while the last is completely free. The exact support witnesses work in all three layers. This gives a multiscale extension of the single corrected outlier in the five-branch experiment, within formal local geometry only.
