# One marked axis generates the full 8×8 algebra, exactly at word length three

In the [20-to-32 composition theorem](https://github.com/eliottcassidy2000/math/blob/428fc2efe758c064de5d80fe29445a0d55d84707/research/sudoku-tiling-six-bit-dictionary-and-20-to-32-composition.md), label matrix units E_(u,v) by u,v in F₂³. The 20 original reports are orbit indicators for simultaneous complement C:(u,v)↦(u+111,v+111) and partial transpose R, swapping the first two row/column coordinates and leaving the third alone. Let S be their span over any field K. Matrix products of two elements of S span the 32-dimensional complement-fixed space. In particular products alone never distinguish one cell from its simultaneous complement partner.

Take the single diagonal operator D with D_(u,u)=1 iff u's third bit is zero. It marks a half of the eight addresses on the **fixed** axis, not one chosen Sudoku column. Let L_j be the span of all products of length at most j using S and D. Then

    dim L_1 = 21,    dim L_2 = 52,    dim L_3 = 64.

These dimensions hold in characteristic two as well.

**Proof.** The constant identity is in S. D is not complement invariant, so the first dimension is 21. Denote the complement-fixed space by A and the reflection-fixed space by B. Products S·S span A by the linked result. Multiplying by D on the left or right preserves reflection invariance of a report because the third bit in both addresses is unchanged by R. Moreover S and D·S together span all B: each orbit of the joint action consists of two R-orbits interchanged by C, and D selects exactly the one whose row's third bit is zero. The two R-orbits never coincide because C flips that bit. Since D²=D, the length-two space is exactly A+B. The dimensions are dim A=32, dim B=(64+16)/2=40 because R fixes 16 cells, and dim(A∩B)=20. Thus dim L_2=52. For any cell (u,v), the sum E_(u,v)+E_(u+111,v+111) already lies in the length-two space. Left multiplication by D or I−D extracts whichever summand is wanted. Hence every matrix unit is in L_3. Nothing in the proof divides by two.

## Which 12 directions actually require the third factor?

There are exactly twelve four-cell orbits. Each is a rectangle of four states under commuting C and R. Restrictions of A+B on this orbit are precisely the four coefficients whose alternating sum is zero:
    
    x_(u,v) − x_(C(u,v)) − x_(R(u,v)) + x_(CR(u,v)) = 0.

Indeed A means constancy along C pairs, B means constancy along R pairs, and their sum has dimension 2+2−1=3 on that orbit; in characteristic two the test is the XOR of its four entries. Each two-cell orbit is unconstrained because R fixes its cells. Thus the missing twelve directions are not missing row or column marginals: each is an interaction of the two symmetries. A third factor reads all of them by preserving the fixed-axis mark until **after** the two-report product.

This is an exact mixed-response XOR test in the [level-five Sudoku/tournament interface](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md): independent single-symmetry repairs cannot recover a mixed square. The mark is one simple diagonal gate; full recovery refers to the linear span of named products, not recovery of a board by only three queries. The [ten unrooted metagraph nodes](https://github.com/eliottcassidy2000/math/blob/c2cdc7707d5d80756c6bb9dd5281eef4422c6a51/research/sudoku-tournament-64-tilings-eight-square-and-quotient.md) remain a distinct, coarser quotient.
