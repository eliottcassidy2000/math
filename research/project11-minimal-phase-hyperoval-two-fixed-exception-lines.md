# Even-field hyperovals extend the minimal-phase fixed optimum in two ranks

The [minimal-phase bound](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md) is sharp for a fixed bank of n=d+2e+s labels precisely when their slope code is MDS. Extended Reed–Solomon gives n≤q+1, but this is not the full attainment range. For every even q≥4, the same sharp **fixed and adaptive** cost (r+1)(q+2) also holds at n=q+2 in these two cases:
- d=3 and 2e+s=q−1;
- d=q−1 and 2e+s=3.

The first uses the regular hyperoval; the second its dual code. These are the two complementary ranks of the same fixed bank. See [Beelen, Glynn, Høholdt and Kaipa](https://backend.orbit.dtu.dk/ws/portalfiles/portal/140496960/BeelenGlynnHoeholdtKaipa_Copy.pdf) for the standard arc-to-code dictionary.

## Explicit physically distinct labels

Use columns (1,t,t²) for t∈F_q plus (0,0,1) and (0,1,0). Three finite columns are independent by Vandermonde. Two finite columns and (0,0,1) give a nonzero determinant from the distinct t. With (0,1,0) the determinant instead uses the distinct t², still distinct because squaring is a field automorphism in characteristic two. An affine column together with both extra columns also gives determinant one. Thus every three columns are independent, giving a length q+2, rank-three code of distance q. Every column is a legitimate different projective label.

Take its dual for rank q−1. For any three coordinates an alleged nonzero dual word supported there would be a relation among at most three of the original columns. Thus dual distance is at least four, and Singleton makes it four. Its generator columns also are legal distinct projective labels: a zero column or a proportional pair would give a word of weight at most two in the original code, whose distance is q≥4. Query all r+1 phases of the selected labels. The earlier label-completion adversary matches the fixed upper bound in both cases.

For example, over F₄ at d=3, one lie plus one erasure takes exactly six completed labels and fixed reads already attain it. Over F₈ at d=7 the same fault load takes ten completed labels and the dual construction attains it. This complements the [adaptive full-support result outside fixed MDS](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/project11-minimal-phase-mixed-one-lie-beyond-MDS.md): q+1 is the Reed–Solomon range, not by itself a certificate of a fixed/adaptive separation. No classification of all MDS parameters or claim about actual Witt calibration is needed.
