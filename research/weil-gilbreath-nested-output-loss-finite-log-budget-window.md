# A finite logarithmic budget window forces near-sharp nested output loss

In the nested interval output model, Q∈[a,b], U given Q uniform on [0,Q], and L=log(b/a)>0 is fixed. Keep the lossless cell below a. A split of one remaining cell increases the budget n by one. Let A_n be the supremum over fixed-prior information loss from replacing U by its cell at budget n. For **every** pair of integers 1≤N<M,
     
    max_(N≤n≤M) e n A_n/L  ≥  1/log 2 − C_L / log(M/N).

The constant is independent of both endpoints and of the schedule before, within, or after the window. This removes the separate N-dependent error term in the [geometric-block finite-window estimate](https://github.com/eliottcassidy2000/math/blob/007d2b57b7f1e3622766c14178ce6e552cddd24c/research/gilbreath-nested-actual-information-optimal-entropy-blocks.md#finite-window-version) and the [refined descendant-budget bound](https://github.com/eliottcassidy2000/math/blob/4a935b5458ce9c356ec5b9975fd706fc560a3869/research/gilbreath-nested-output-quantizer-sharp-worst-prior-loss.md#finite-windows-and-rigidity-for-the-information-criterion). It does not claim the finite-window error term is sharp.

## A moving, rather than constant, entropy cutoff

Write α=max_(N≤n≤M)e n A_n/L, normalize log widths to sum one, and restrict to α≤2 (otherwise the conclusion holds). The [one-bin exact loss](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md) divided by width stays bounded away from zero on (0,L]. Hence at each stage in the window the largest normalized width is O_L(1/n). Take
     
    h_n = (α+n^(-1/2))/n.

Let m be the number of widths above h_n. If m>0 the [subcollection prior lower bound](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md), scaled by e n/L, gives
     
    α ≥ α+n^(-1/2)−O_L(1/n+1/m).

The 1/n term follows by expanding the reconstruction cost at widths O_L(1/n); the 1/m term is the triangular-prior marginal penalty. Thus m=O_L(√n) (enlarge the constant for the bounded range of small n). Their **total** normalized width is O_L(n^(-1/2)).

On a partition x define the [clipped entropy](https://github.com/eliottcassidy2000/math/blob/8a5f020788a63247059f8c6acd515022023f5696/research/weil-gilbreath-nested-output-information-universal-sharp.md) H_h(x)=Σ x log(1/min(x,h)). At a fixed h, one split increases it by at most h log 2. This bound also holds for a parent above h: each child below h contributes z log(h/z); if both are below h the sum is at most x log(2h/x)≤h log 2 for x≥h. One child alone costs at most h/e.

First split at h_n and then decrease the cutoff to h_(n+1). Only cells of the **new** partition wider than h_(n+1) can contribute to the cutoff movement. Their total width is O_L((n+1)^(-1/2)), and
     
    log(h_n/h_(n+1)) ≤ (3/2) log(1+1/n).

Thus cutoff movement costs O_L(n^(-3/2)) per step, and the added split term n^(-3/2) log 2 is summable as well. Summing inside the given window gives
     
    H_(h_M)(partition_M)−H_(h_N)(partition_N)
      ≤ α log 2 · log(M/N) + O_L(1).
     
No assumptions on gaps at earlier or later budgets enter this bound.

## Boundary accounting

For any normalized partition with n cells,
     
    log(1/h) ≤ H_h ≤ log(1/h)+n h/e

by x log(h/x)≤h/e. At the initial endpoint N, n h/e≤3/e. At the terminal endpoint M use the lower bound; h_N/h_M≥M/N because the numerator α+n^(-1/2) decreases. Hence the entropy gain is at least log(M/N)−3/e. Combining both directions proves the claim. A direct contrapositive: keeping e n A_n/L below 1/log 2−η throughout a window forces its multiplicative stretch to be at most exp(C_L/η).

## Archive parallels and scope

- The [Beatty–Pell address ledger](https://github.com/eliottcassidy2000/math/blob/57d1d8e6b6ef1501bc5a09d23d9e41095c846e8a/07-reflections/beatty-pell-crossover-word-and-lrc-address-ledgers.md) distinguishes an address from its visible token. Here total width above a moving threshold is the retained charge, not the number of labeled bins.
- The [cyclotomic simplex–cuboid note](https://github.com/eliottcassidy2000/math/blob/f40e3d0f462ba41586ec58c9e570ead671cd8390/05-knowledge/results/simplex_cuboid_cyclotomic.md) suggests separating the main scaling law from its correction. Here the positive cutoff perturbation simultaneously makes the extra split cost and the charge for cutoff motion summable.
- The [aliquot fixed-point carrier](https://github.com/eliottcassidy2000/math/blob/c310115144b41fb18824eafb1bf69e9925a516e2/07-reflections/perfect-aliquot-fixed-point-carrier-s645.md) keeps constituent prime-power factors before passing to a scalar statistic. Here the proof likewise keeps the within-cell charge until the final entropy normalization; this is a proof-design analogy, not an arithmetic identification.

The model is the provided nested suffix law, under interval output labels. This theorem gives no estimate for the actual prime heights or for arbitrary noninterval encoders.
