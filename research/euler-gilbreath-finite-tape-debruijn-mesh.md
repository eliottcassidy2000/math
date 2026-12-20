# A deterministic de Bruijn mesh improves the finite-tape mixture upper bound

Let M=A^L windows of length L be drawn from a fixed alphabet of size A≥2. All tapes start with the same marked entrance. Their occupation weight at step j is (1−q)q^j. At the finite-tape scale of [Gauss's threshold](https://github.com/eliottcassidy2000/math/blob/7d34ffd0286a7892536fab0e782cf7bf40f4959b/research/gauss-gilbreath-long-overlap-finite-tape-mixture-threshold.md), take K∼cM/L and q=exp(−τ/L), with c,τ>0 fixed. An explicit equally weighted K-tape construction gives

    limsup E_K ≤ 1−e^(−τ) + e^(−τ) V(τ/c),

where E_K is the infimal TV to uniform and

    V(x)=1/(1−e^(−x)) − 1/x − (1/x) log[x/(1−e^(−x))].

In particular V(x)=x/8+O(x²) for x small, giving O(1/c) excess in this upper bound, rather than the O(1/√c) obtained directly by iid-window variance. This is an upper bound, not a claim of exact finite-intensity optimization.

Take one cyclic de Bruijn word of period M, so each window label occurs exactly once. Start K copies at offsets iJ, 0≤i<K, where J=floor(M/K). From the common entrance, append L letters to reach the chosen starting window of each copy, then follow that copy forever. The cumulative mass before the starts is 1−q^L, and arbitrary early behavior can be charged that much TV. In the normalized late occupation, the mass at index e of the cyclic word equals

    (1−q)/[K(1−q^M)] Σ_(i=0)^(K−1) q^((e−iJ) mod M).

Except for the last gap, the evenly spaced starts give a geometric progression of ages with common gap J. The last gap has an added remainder r=M−KJ<J. At an ordinary position e=bJ+j, 0≤b<K, 0≤j<J, the progression agrees with the ideal one for its first b+1 terms; subsequent terms are translated by r. After multiplication by M the pointwise error relative to the ideal late density M(1−q)q^j/[K(1−q^J)] is O_(c,τ)(q^((b+1)J)+q^M). Its average over all ordinary positions tends to zero, since q^J→exp(−τ/c)<1 and K→∞. The exceptional r positions have fraction O(1/K) and bounded normalized density, hence do not affect limiting TV.

Under a uniform index, j/J is asymptotically uniform on [0,1]. The late density is therefore x exp(−xu)/(1−exp(−x)), with x=τ/c. Integrating the positive excess over 1 up to its single crossing gives V(x); expansion gives the small-x result. All tapes here are constructed binary or block words, with no claim of prime attainment.

## Exact limiting excess of this mesh

The early measure is asymptotically supported on a set of vanishing uniform mass: stop at L−floor(√L), when the common entrance still prescribes at least √L symbols. The omitted √L early steps have mass O(L^(-1/2)). The normalized late density is uniformly bounded for fixed c,τ, so the late measure of those early cylinders is negligible. Consequently the full construction has exact limiting TV
    
    1−e^(−τ) + ∫_0^1 (B exp(−xu)−1)_+ du,
    x=τ/c,  B=e^(−τ)x/(1−e^(−x)).

When B≤1 the extra integral vanishes, recovering [Gauss's independent cap criterion](https://github.com/eliottcassidy2000/math/blob/2c3125ef074e938c56065ecb829b287b92d5d25f/research/gauss-gilbreath-critical-tape-bank-constant-bounds.md), now allowing equality. When B>1 the crossing is strictly inside (0,1), since B exp(−x)<1. The extra integral is exactly (B−1−log B)/x. Thus the mesh resolves its own finite-intensity curve, not just its threshold for matching the unrestricted optimum. Other banks may still improve the curve below the cap.
