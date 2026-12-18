# Five named words, ten pair reports: sharp hidden quartet XOR

Fix five named words in a binary cube. Report all ten pair distances; withhold the weight of the XOR of four designated words. If the minimum pair distance is required to be at least 2s, s≥1, an absolute gap of 4j, j≥0, is possible at width n if and only if

    r=max(s-j,0),
    n >= 4j + 3r + ceil(max(r-j,0)/3).

All gaps are multiples of four. For example at distance at least four, width seven hides a gap of four and width eight hides a gap of eight. The former cannot be seen in the [all-proper-XOR model](https://github.com/eliottcassidy2000/math/blob/cd7f0921c94540b0bfce959760199e1a3188eb64/research/split-witt-top-xor-budget-four-through-eight-names.md), where full XOR ambiguity instead moves in steps of eight. At separation six an eight-unit gap already fits width eleven, versus twelve for all proper XORs.

## Lower bound: peel on the quartet, charge on all five

Forget the fifth word temporarily and translate by one of the four designated words. The six distances give the three linear and three quadratic nonzero Walsh coordinates in the three-bit column histogram; the width gives the constant. The only difference is therefore an integer multiple of the full parity character. This is the [quartet parity trade](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15aba4cd380de1324edbf5bef189cdd0401e9dad/sources/witt-four-name-overlap-exact-width-distance-budget.md). Strip j parity banks, four columns apiece, on each board (ignoring the fifth label when choosing columns). One side strips the even quartet bank, the other the odd bank. The gap is exactly 4j; each side pays 2j toward each of the six quartet distances.

Use the side that strips the even bank. In each such bank the quartet has one constant column and three balanced cuts. The fifth label can be opposite at most four quartet entries in the constant column and exactly two in each balanced column. Hence that bank pays at most ten toward the sum of the four distances incident to the fifth label. The remaining n−4j columns must supply quartet pair sum at least 12r, hence need at least 3r columns because a quartet cut pays at most four. If j≤s, they must also supply total five-name pair sum at least 12r+8s−10j=20r−2j; a five-name cut pays at most six. Taking the maximum of these two lower bounds gives 3r+ceil(max(r−j,0)/3). If j>s just use n≥4j. The different remaining fifth-label columns on the two boards need not be equal: the lower bound uses only the even board.

## Matching construction

Anchor the fifth label at zero, number the quartet bits from zero to three, and encode columns as hexadecimal or ordinary integer masks. The two length-four blocks

    (15,3,5,9)    versus    (1,13,11,7)

give all six quartet distances two, and distances from the anchor (4,2,2,2). Their quartet XOR weights are 0 and 4. Repeat j times. In u=min(j,r) shared length-three blocks (6,10,12) the anchor agrees with bit zero's word, and all other pairs have distance two. The j large distances from the first blocks pay for the u missing anchor-to-bit-zero contributions. Append a shared ordinary five-word code at distance 2t, t=r−u. Width ceil(10t/3) suffices: use t div 3 copies of the ten 2|3 cuts (each named pair separated six times), with remainder seeds consisting of five even length-four words at distance two or five words of the length-seven binary simplex at distance four. The total width is 4j+3u+ceil(10t/3), exactly the bound. Add common zero columns if desired. All distances can be made even. Construction weights and all ten distances were replayed for 5,950 pairs (1≤s≤100, 0≤j≤s+8).

The two gates in the argument are different: forgetting the fifth word gives a one-character kernel, but retaining its pair distances supplies an independent cut charge. This is a finite named cube statement, not an unlabelled-board reconstruction or an arithmetic descent result.

## Odd separation: exactly one shared puncture

At minimum distance d=2s+1, s≥0, the exact minimum width for a gap 4j is 4j if j≥s+1. For j≤s it is

    r=s-j,
    n_min=4j+3r+2+ceil(max(r+1-j,0)/3).

For the lower bound, parity of word weight partitions the quartet into two classes; at least two of the six pairs have even distance and must meet d+1. Among all five words there are at least four such pairs. The original quartet and five-name pair sums are therefore at least 6d+2 and 10d+4, respectively. Strip the j banks on the even board as before. The shared-width lower bounds become ceil((12r+8)/4)=3r+2 and ceil((20r+14−2j)/6)=3r+2+ceil((r+1−j)/3); their maximum is the stated answer. For attainment at j≤s, take the even-separation construction for 2s+2 and puncture one of its common columns (which exists since its residual r+1 is positive). Every distance loses at most one, and the hidden gap does not change. For j≥s+1 the banks suffice alone. Replayed all ten reports and the exact gap for 2,190 odd-parameter pairs (0≤s<60, 0≤j≤s+6).

Example: at distance five and gap four, the optimum is nine columns. The even case was also obtained independently in [the companion atlas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e2d343738a10d223e5da7324c7d0d89c186937db/abstract-concepts/witt-five-name-pair-only-quartet-xor-exact-width.md).
