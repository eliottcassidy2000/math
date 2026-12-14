# Two independent tournament sheets: exact price spectrum and the triangle exception

Extend [Euler's same-orientation quintic example](https://github.com/eliottcassidy2000/abstract-structures/blob/2da2bbbb64e1f5af3aa2af3219b4c4db6e3eb66a/cards/marked-ray-escape/lucas-saturated-quintic-tournament-deficit.md) and [the saturated two-sheet alphabet](https://github.com/eliottcassidy2000/math/blob/cf2a43908267ebc84f29d0b4aa458694ac7f0838/research/gilbreath_quintic_32_row_twenty_direction_saturation_20261214.md). There are two copies of the positive parity half of t seed signs, with t odd, L=2^(t-1). Keep both copies of all t seed columns. For each unordered pair {i,j}, use two named columns x_i+x_j and x_i-x_j (canonical order). Choose independently, on each column, which endpoint sheet 0 reads; sheet 1 reads the other endpoint. Use the canonical minus sign at its named endpoint whichever sheet reads it. This is a pair of possibly different tournaments. Their combined outdegree sequence d_i counts where each seed is read on sheet 0; sheet 1 sees 2(t-1)-d_i. All t² physical columns have unit weight. Every odd moment of degree less than t still vanishes, and the whole folded alphabet is identical.

Let R=max d_i-min d_i. For every odd t>=5,

    deficit = (L/2)(2t-R);
    matching cut price = L(t²-t)+(L/2)R;
    possible R = 0,2,3,...,2(t-1).

In particular the complete 32-site quintic spectrum for this compiler is **320, 336, 344, 352, 360, 368, 376, 384**. The missing 328 is forbidden by integer degree conservation, not by the parity-half data. Odd increments in R are possible here but never when the two tournaments are required to agree.

## Why the sheets decouple for t>=5

The minimum within-sheet deficit per pair is m0=1+min d_i and m1=1+2(t-1)-max d_i respectively; pair by flipping all but a cheapest-coordinate sign to attain it on the entire sheet. Each crossing removes one site from each sheet. Write a for the number of seed signs unchanged between its endpoints. a is odd by the positive parity condition.

If both choices on an unordered seed pair agree, its plus and minus contributions give exactly one equal physical sign across sheets. If they disagree, the contributions can deviate by one from that baseline, but only if one of the two corresponding seed signs changes and the other does not. Indeed with z_i=x_i y_i, the deviation is ±(x_i y_j - x_j y_i)/2, and vanishes when z_i=z_j. Thus every crossing has deficit at least

    binom(t,2) - a(t-a) + a >= (t²-1)/4.

For odd t>=5 this is strictly greater than t, whereas (m0+m1)/2=t-R/2<=t. Counting removed sites shows every crossing matching is strictly worse than the internally paired optimum, proving the exact deficit. The median bill is Lt² since every signed column is balanced. The same argument gives a sufficient weighted separation test: if the seed prices are v_i and the two columns of each unordered pair have common price u_ij, use crossing lower bound U-u(delta A)+sum_{i in A}v_i, where U=sum u_ij and A is the odd set of unchanged coordinates. If it is at least half the sum of the two effective within-sheet minima for every odd A, the two internal matching books attain the full optimum.

## The achievable degree range

The mean d_i is t-1. A nonconstant integer sequence of integral mean cannot have range one. To realize the rest, start with each pair split between the two directions, so every d_i=t-1. Distinguish two vertices A,B. A shared leaf can transfer one unit from B, through the leaf, to A by turning both copies on the two leaf edges to the directions A→leaf→B; the leaf itself is unchanged. The A–B pair gives the same transfer directly. For even range 2k, use k of these t-1 two-endpoint transfers, giving deviations (k,-k,0,...). For odd range 2k+1, 1<=k<=t-2, use k shared or direct transfers and one further free leaf edge from A to a leaf. This is possible by reserving one leaf (the remaining t-3 leaves plus the direct edge suffice). Deviations are (k+1,-k,-1,0,...), yielding the desired range.

## Exact first exception at t=3

A crossing always costs >=2 by the same cut bound (using a=1 or 3). For R>=2, (m0+m1)/2<=2 and internal matching remains optimal. If R=0, every edge must be split or none must be split: once an edge is split, both its endpoints need one each from their other edge, forcing those edges to be split too. With none split, every crossing costs >=4, and the deficit is 12.

With all three split, the crossing cost can be 2,4,6. For each index i of the single unchanged seed sign, exactly one crossing has cost 2: both deviations on the two opposite-cut pairs must be -1. These two conditions prescribe x_i x_j for both j!=i, uniquely specifying the positive-parity word. The three cheap edges have distinct endpoints: making a second index j the unchanged one reverses the required product on pair i,j. The same comparison at the other sheet shows the other endpoints are distinct. Use any two cheap edges and pair the remaining two sites on each sheet (each internal deficit 3), obtaining 10. Four crossings cannot do better: at most three cost 2 and the fourth costs at least 4. Zero crossings costs 12. Thus only at t=3 with all pairs split does crossing strictly help. Independent perfect-matching enumeration of all 64 orientation pairs found just these eight exceptions; for t=5 we additionally checked all crossing costs in 15,000 sampled orientations (minimum 7).

## Atlas routes and scope

- [Lucas overloaded cut accounting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-flow-cut-budget.md): the jump changes what can be paid jointly. Here a crossing's surcharge is controlled by the actual cut of unchanged marks, not declared comparable by rank.
- [Odd-prime Frobenius minimal palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-odd-prime-degree-minimal-palette.md): repeated bank placements can have the same vocabulary but operationally different addresses.
- [Proper odd-prime affine translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-prime-affine-rigidity-by-contraction.md): a comparison that looks locally non-generating becomes decisive when the same mark must travel across the entire frame. Here independent endpoint choices change the range of the integral global account.

This is a genuine tournament dictionary for a symbolic cycle cut price; it does not assert that real prime gaps choose a given sheet placement or prove Gilbreath.
