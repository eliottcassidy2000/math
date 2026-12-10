# The four-simplex multiplier dictionary for 2, 3, 4, 8, 9 and 27

December 10, 2026. The [tetrahedral multiplier dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796886299623689) and [three-dimensional solid comparisons](platonic_multiplier_dictionary_octahedral_dodecahedral_20261210.md) invite the next simplex dimension. For positive pentatope numbers (four-simplex numbers) P(n)=binom(n+3,4), n≥1, the entire list for these multipliers is
    ×2:  35 → 70  (indices 4 → 5)
    ×3:   5 → 15 and 70 → 210  (indices 2 → 3 and 5 → 7)
    ×4, ×8, ×9, ×27: none.
This uses complete integral-point tables, not a bound on the index.

## Shift and choose the more useful quotient

Write B=2n+3, F(B)=(B²−1)(B²−9), so P(n)=F(B)/384 and positive indices correspond to B≥5 odd. Let A be the analogous output coordinate, and t the multiplier. The equation F(A)=t F(B) becomes W²=tB⁴−10tB²+9t+16 with W=A²−5. The map
    X=tB², Y=tBW,    Y²=X[X²−10tX+t(9t+16)]
gives one elliptic quotient. The other orientation uses Z=B²−5:
    X=tA², Y=t² A Z,    Y²=X[X²−10tX+t²(16t+9)].
The key is to preserve *integrality* while changing to the database coordinates. Use the first quotient for t=2,3,4,8,9, and the second at t=27.

The following affine/scaling maps convert the quotient's coordinates (X,Y) to minimal-model coordinates (x,y). The labels and the integral x-coordinates come from the rigorous [Cremona data file through 9999](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999) and [the file through 19999](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.10000-19999). The [reviewed LMFDB reliability note](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q) describes the independent Magma and Sage verification of the integral-point data.
    t    Cremona     map from model to quotient     first possible positive coordinate(s)
    2    1088j2      X=x+7,     Y=y                 B=5,11
    3    6192d2      X=x+10,    Y=y                 B=7,13
    4    156a2       X=4(x+3),  Y=8y                none
    8    9856b2      X=4(x+7),  Y=8y                B=7
    9    1746b2      X=4x+29,   Y=8y+4x             none
    27   13104o4     X=9(x+10), Y=27y               A=7,11,21,183

For completeness the respective Weierstrass coefficient vectors of these six models are
    [0,1,0,-65,-161],       [0,0,0,-171,-710],
    [0,-1,0,-20,-24],       [0,1,0,-89,-329],
    [1,-1,0,-114,-406],     [0,0,0,3669,37690].
Substitution checks every row. Integrality is automatic at 2,3,8,27. At t=4, Y=4BW is divisible by 8 since W≡4 mod 8 for odd A. At t=9, x=(9B²−29)/4 is an odd integer, and Y=9BW≡4≡4x mod 8, giving an integral y. Thus the filtered coordinate lists do not omit solutions whose minimal model coordinates would be nonintegral.

## Read the marked candidates, not just their projections

For ×2, B=5 gives target 768 strictly between F(5)=384 and F(7)=1920, whereas B=11 gives A=13 exactly. For ×3, the two surviving bases give A=9 and 17, as in [the gap-four classification](harmonic_collatz_phase_ratio_three_gap_four_elliptic_quotient_20261210.md). In the earlier reverse quotient there is also an A=5 projection, which cannot lift because it would require B²=5±12. For ×8, 8F(7)=15360 lies strictly between F(11) and F(13). For ×27, F(7) and F(11) are not divisible by 27; F(21) lies strictly between 27F(9) and 27F(11); and F(183) lies strictly between 27F(79) and 27F(81). Strict monotonicity of F on odd A,B≥5 completes the finite exact checks.

Thus tetrahedra and their next simplex dimension already separate arithmetically: the tetrahedral dictionary supports ×4 and ×9 but not ×3, whereas the four-simplex dictionary supports ×3 but neither ×4 nor ×9. These are exact multiplier relations, not assertions about additive covering conjectures.
