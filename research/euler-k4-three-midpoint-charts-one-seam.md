# Three K4 midpoint charts share one missing bit

Label the leaves a,b,c,d and begin with the bottom matching ab|cd. Write its formal integral register as

    S=a+b+c+d,   R=a+b−c−d,   P=a−b,   Q=c−d.

Do not initially assume these integers lift to integer leaves. The other bottom matchings ac|bd and ad|bc have registers respectively

    (S, P+Q, (R+P−Q)/2, (R−P+Q)/2),
    (S, P−Q, (R+P+Q)/2, (R−P−Q)/2).

These identities follow by substituting the rational leaf inverse. Both other charts are integral simultaneously, exactly when R+P+Q=0 mod 2. Thus the two K4 comparisons are not two independent binary tests. Together they add exactly one bit, the XOR of the three contrasts. The common quadratic norm is S²/4+R²/4+P²/2+Q²/2; it holds for all rational leaf inverse values whether the seam vanishes or not.

This still does not certify integral leaves. The exact three lift conditions inside the first chart are

    R+P+Q=0 mod 2,
    S+R−2P=0 mod 4,
    S−R−2Q=0 mod 4.

In fact the last two already imply the seam; the displayed three describe the sequential viewpoint, not independent read requirements. Once the seam holds, the last two mod-four numerators agree modulo four, since their difference is 2(R−P+Q). Hence only a single mod-four check remains. Thus the all-chart integral register has index two in the raw chart, and the genuine integer-leaf lattice has index four within that common register. For a witness passing every chart but still failing the leaf lift, take (S,R,P,Q)=(1,0,0,0), whose four leaves all equal 1/4. For a witness detected by both alternate charts take (0,1,0,0).

This gives a concrete interaction between the archive's [three K4 matchings](https://github.com/eliottcassidy2000/math/blob/c348170fd7158ae032f137b281c82f9bdb1277ac/07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md), the [midpoint integer seam](https://github.com/eliottcassidy2000/math/blob/bd18ab20118aa9c4b7280cf0fd5a21ff85d86a55/research/euler-halves-odds-evens-dyadic-pythagorean-gluing.md), and the physical versus pooled register distinction. Three perspectives can all retain rational energy, while the two added perspectives test the very same XOR and both miss the remaining root-normalization datum. For disjoint four-leaf blocks the seams are independent and the local indices multiply; this does not imply independence for overlapping blocks.

## All balanced charts at every depth

On N=b^h leaves require integrality in every balanced b-ary chart, meaning every chart obtained by permuting the leaf labels before recording. This holds precisely when all rational leaf values have the same fractional part t and Nt is an integer. Necessity: any two labels can be made into a bottom reference and one of its siblings in some chart, so their difference must be integral; the common root then forces Nt integral. Conversely, any node compares child sums of equal sizes, so the common fractional part cancels, and the root condition supplies the remaining integral reading. Thus the intersection of all chart-integral lattices in leaf space is Z^N + (1/N)Z·1. The quotient by genuine integral leaves is cyclic of order N, detected by the root sum modulo N after subtracting the integral pair differences against a named reference. Every balanced perspective can be satisfied simultaneously while a single constant fractional direction survives. At four leaves this is exactly the residual mod-four test above.
