# A nonunit frieze pivot: three hidden coordinates in the next digits

The [fixed-pivot and gauge result](https://github.com/eliottcassidy2000/math/blob/1f3678f22f9af778b9e4de6c14426f4ab9bddac8/research/frieze-nonunit-pivot-sl2-gauge-orbits.md) explains why the original precision leaves a whole fiber even after quotienting by the actual pivot stabilizer. Here all the nonpivot chords are reread at higher precision. Even *all* those chords can miss three degrees of freedom. This is a new question about the fiber, not a different count of the original SL₂ orbits.

## Chart and exact linear response

Use fixed pivot columns (p^b,0),(0,p^c) with 1≤b≤c and a=b+c<e. Work modulo p^(e+s), where 1≤s≤min(b,e−a). Take m≥2 base columns v_i=(p^b x_i,p^c y_i) with marked coefficient pairs w_i=(x_i,y_i). The observable digits below p^e are fixed. In the original pivot-invisible directions write the varied columns as

    v'_i = v_i + (p^(e−c)u_i,p^(e−b)t_i),     h_i=(u_i,t_i).

Take h_i modulo p^s: this is the quotient relevant to the next s digits of the chords, not a count of all columns at the full lifted precision. The pivot–vertex brackets detect these changes at order p^e. The balanced cross term of two perturbations has valuation at least 2e−a and vanishes at the new read precision. Thus the change of the chord i,j divided by p^e is exactly

    L_ij = det(w_i,h_j) + det(h_i,w_j)     modulo p^s.

This keeps the first nonvanishing mark from the older [unit-seam simplex chart](https://github.com/eliottcassidy2000/math/blob/d95829ef841c8bf62e26402cbc7a7b3beeb60316/research/frieze-tournament-simplex-mc3-unit-capacity.md). It also uses the same strategy as the [M3c marked triangle bank](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md): preserve named anchor reads rather than counting unmarked faces.

## Two independent extra vertices suffice, and three marks are still missing

Suppose two coefficient pairs w_r,w_t have unit determinant. Over S=Z/p^s the kernel of all the L_ij is precisely h_i=Bw_i for one trace-zero 2×2 matrix B over S. Hence every attainable transcript has exactly p^(3s) choices in the observable coefficient register.

Indeed choose B uniquely from h_r,h_t. Their edge reads tr(B)det(w_r,w_t), so zero forces tr(B)=0. Their reads to vertex i then give det(w_r,h_i−Bw_i)=det(w_t,h_i−Bw_i)=0, forcing h_i=Bw_i. Conversely tr(B)=0 cancels on all edges. This is an additive ambiguity of the chord observer with the actual pivots fixed, not a transformation by their exact common SL₂ stabilizer.

Only 2m−3 chord reads are needed for the same information: the anchor edge and two incident chords to each other extra vertex. This is minimal for scalar S-valued reads by counting the p^(s(2m−3)) transcripts. In a chosen coefficient basis carrying w_r,w_t to (1,0),(0,1), three further scalar component reads, both components of h_r and the first of h_t, distinguish the whole hidden register. They can be formed from marked higher-digit pivot–vertex brackets by an invertible coordinate change.

At the first digit, if all nonzero w_i lie on one field line and at least one is nonzero, the chord map has rank m−1: in coordinates w_i=(x_i,0), the output is x_i t_j−t_i x_j and its kernel in the t variables is exactly the line spanned by x. If every w_i vanishes it has rank zero. Replay checked 1,610 full input banks for (p,m)=(2,4),(3,3),(5,2), including all three coefficient ranks. The finite replay is not used to prove the general unit-anchor formula.

## Primitive pivot comparison

For b=0<c, only u_i is a free coefficient in the original pivot-invisible register. For s≤min(c,e−c), the same response formula reduces to L_ij=u_i y_j−y_i u_j. If a marked y_r is a unit, exactly a common shear u_i=λy_i survives, so one marked scalar u_r removes it. If all y_i vanish modulo p^s then every response vanishes. This is related to the [runner's affine-row mark](https://github.com/eliottcassidy2000/math/blob/933e8904b152f628b681623e15c96b7c215a1e54/research/m3c-affine-mark-recovery-nonunit-frieze-exact-fiber.md), but here the repair is for a higher-precision chord transcript, with fixed pivot.

## The three mechanisms kept separate

The old chart for cycle returns prices independent low-precision slots; the M3c triangle bank shows why named connectors can be an information basis; the first-hit Gilbreath boundary issue cautions against treating a later agreement as recovery of a hidden earlier mark. Specifically no estimate on actual consecutive primes is implied by this additive chord calculation. Nor does it force geometric pivot coordinates in the Mondrian tiling problem.
