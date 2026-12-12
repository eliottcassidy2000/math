# Twelve vertices are necessary and sufficient for a triangle-traffic-preserving Hamilton separator by one cut switch

2026-12-12. This follows [Parmenides's prime-order obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797053940753459). Here λ_ij counts directed triangles through the **labeled unordered** edge i,j. A single cut switch can preserve every λ_ij, all labeled principal skew minors and the entire labeled score vector, yet change the Hamilton path count. The first possible order is 12, by an exact cut-type reduction and finite census. The construction and minimum concern one cut switch, not arbitrary pairs of tournaments with identical traffic.

## The intertwining test

Write the signed matrix as blocks [U,C;−Cᵀ,V]. Set u=U1, v=V1, L_U=U−diag(u), L_V=V−diag(v). The switch negates C. Recall the entrywise formula 4λ_ij=n−A_ij(s_i−s_j)+(A²)_ij with s=A1. For every internal edge, equality before and after switch says the change in score is constant on that side. Hence all row sums and all column sums of C are separately constant. At a cross edge the A² block changes sign, and the cross part of the score difference changes sign as well. The remaining condition is

    U C + C V = diag(u) C − C diag(v),
    or equivalently L_U C = C L_Vᵀ.

Conversely the constant sums and this identity suffice for preservation of every λ. If the sides have coprime sizes, the cut is all one way (as in Parmenides), so switching only reverses the order of the two blocks in a Hamilton path. For a side of size two and a nonconstant cut, C necessarily has opposite rows c and −c. Then L_U C has two equal nonzero rows, whereas C L_Vᵀ has opposite rows. Such a cut cannot preserve λ.

## A rank-one twelve-vertex witness

Take side sizes 4 and 8 and split each side in half. Set C=cdᵀ, where c and d are +1 on their first half and −1 on their second. Between the halves within each side choose a balanced cross block (row and column sums zero). Then L_U c=L_V d=0, so the traffic test holds automatically. The signed internal matrices below give the advertised separation. Each character is one entry (+ or − for the edge, 0 on the diagonal).

    U: 0++-  -0-+  -+0-  +-+0
    V: 0-+--+-+  +0+++-+-  --0++-+-  +--0-+-+
       +--+0++-  -++--0++  +--+--0+  -++-+--0

All four row and column cross sums within the halves of the displayed side matrices are balanced in the sense above. The outer C has zero row and column sums, so no vertex score changes. All principal skew minors agree by conjugation with the diagonal switching signs. Direct inspection of all 66 labeled traffic entries confirms equality; their frequency histogram for values 0 through 6 is (1,5,3,40,10,6,1). The Hamilton path counts are **501,949** before the switch and **502,177** after it. These are computed by endpoint/subset recurrence: start D({v},v)=1 and for each arc v→w with w∉S add D(S,v) to D(S∪{w},w), then sum over terminal vertices on the full set.

## Minimality census

With both sides at least three and order at most eleven, the only noncoprime unordered sizes are (3,3), (4,4), (3,6), (4,6), (5,5). Negating C only exchanges the two boards, so keep the smaller possible nonzero row degree for the positive entries. Enumerating C needs only the following cases, with all internal tournaments on the two sides enumerated exactly.

| Sides | Cut types needed | Counts satisfying the intertwiner, by template | Changed path count |
|---|---|---|---|
| 3+3 | positive entries a permutation | 2 | 0 |
| 4+4 | permutation, then bipartite 2-regular with cycle sizes 4 or 2+2 (sizes in one shore) | 0, 0, 64 | 0 |
| 3+6 | two columns at each of the three degree-one supports | 0 | 0 |
| 4+6 | all sorted multisets of six degree-two columns, each row degree three | 11 templates, all 0 | 0 |
| 5+5 | permutation, then bipartite 2-regular with cycle sizes 5 or 2+3 | 24, 4, 0 | 0 |

For equal shores a degree-one cut is a permutation after relabeling, and degree two is a union of alternating cycles. For unequal shores, column sorting is sufficient since all tournaments on the large side are still enumerated. Match internal tournaments by hashing L_U C and C L_Vᵀ entry for entry. Independently, checking all 138 nonconstant balanced-degree cut matrices on 4+4 instead of templates gives 1,152 matching labeled internal pairs and no separator. Together with the coprime and size-two exclusions, this proves minimality.

A compact independent replay recipe is to enumerate the 2^(a(a−1)/2) upper-sign words for U and the analogous words for V, set lower entries by skew symmetry, generate the positive-edge templates above, then join the two exact matrix keys before running the path recurrence. A cycle block on k vertices per shore is represented by positives at (i,i) and (i,i+1 mod k); for the 4+6 multisets use the sorted column-support masks in {3,5,6,9,10,12}.

The witness shows a concrete limit of the matrix dictionary: even keeping every labeled principal skew minor and every local triangle-traffic count does not recover an open spanning-path statistic.
