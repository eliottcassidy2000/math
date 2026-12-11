# Degenerate reverse Smith digits in the dyadic wedge

[Hardy's full reflection](hardy_dyadic_wedge_bulk_full_smith_reflection_20261211.md) assumes the weights and all tail sums are units. Keep the tail sums invertible but allow individual weights to vanish modulo 2. The opposite spectrum need not remain a reflection: loss of the first low bit can **replace two successive singleton pivots by three pivots on the second digit**. This follows from a single binary carry tensor, without a genericity assumption.

Let L≥2, and let B be any circulant over a 2-adic DVR with coefficient word

    B_i = Σ_(s=0)^L w_s 5^(i mod 2^s).

Assume A=Σ_s w_s is a unit. Put T_a=Σ_(s≥a)w_s (zero if a>L), δ=4T_1, γ=24T_2, and c=γ−2δ−δ²/A. The Smith multiplicities at exponents 0,1,2 are 1,0,0. The next two multiplicities, at 3 and 4, are exactly:

| Condition | digit 3 | digit 4 |
|---|---:|---:|
| w_1 unit, w_2 unit | 1 | 1 |
| w_1 unit, w_2 nonunit | 1 | 0 |
| w_1 nonunit, w_2 unit | 0 | 3 |
| w_1 and w_2 nonunits | 0 | 1 if c/16 is a unit, otherwise 0 |

No condition on the higher w_s is needed. For the weighted original matrix C from Hardy's note, the same table reads at exponents 2L−2 and 2L−3 (since B=2^(2L+1)C^(-1)), if all S_s are units. Here w_1 and w_2 are units exactly when g_1 and g_2 are units respectively, by the inverse-tail difference and the odd geometric prefactors. The further c/16 check is truly a higher precision check, not a residue pattern of the two weights.

## One carry calculation

Permute columns so that entries have indices x+y, and eliminate the pivot A=B_0. Write a,u for bits 0,1 of x and b,v for bits 0,1 of y. Modulo 32 the coefficient word is A+δ·bit0+γ·bit1+16T_3·bit2. Indeed 5,5²,5⁴ reduce to 1+4,1+24,1+16, cross products vanish, and 5⁸=1 modulo 32. At L=2 the absent third input bit has coefficient zero.

The first two carries are ab and uv+(u+v)ab modulo 2. The second digit itself has integer additive defect ab−2[uv+(u+v)ab] modulo 4. Consequently the Schur complement is exactly

    B_(x+y) − B_x B_y/A
      ≡ c ab + 16 w_2 [uv + (u+v)ab]   (mod 32).

In particular c/8 ≡ w_1 mod 2. If this is nonzero, the valuation-3 pivot deletes the a and b directions. The remaining matrix divided by 16 is w_2 uv; correction through the valuation-3 pivot after deleting the a and b terms has valuation ≥5. Thus there is one valuation-4 pivot iff w_2 is a unit.

If c/8 vanishes, divide the whole display by 16. Over the residue field the three functions a,u,au are independent (take x=1,2,3), and similarly b,v,bv. The coefficient matrix in those bases is

    [ c/16    0      w_2 ]
    [   0     w_2     0  ]
    [  w_2    0       0  ].

It has rank 3 if w_2 is a unit and otherwise rank equal to the unit test on c/16. This proves all cases and identifies the crossing terms that the one-bit projection would lose.

For a minimal instance with the three-pivot jump, use L=2 and original weights (g_0,g_1,g_2)=(0,0,1), with all S_s=1. Then C=2(I−5X) has Smith exponents (1,1,1,5); its scaled inverse has (0,4,4,4). The formula is a weighted stationary-symbol statement, not yet a finite-wedge boundary calculation.
