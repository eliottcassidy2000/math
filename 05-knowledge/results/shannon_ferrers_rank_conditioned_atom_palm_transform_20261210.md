# A rank-conditioned Palm transform for Ferrers tail atoms

In the [two-form wing recursion](shannon_ferrers_atom_sign_exact_two_form_recursion_20261210.md), label the single contribution made at dimension one the *terminal jump* X_s (set it to zero if state one is skipped or its pair does not mark). Write W_s=X_s+B_s. For s≥1, and for fixed Q, conditioning that the terminal jump is exactly Q^k gives

    Q^(2k) Pr(X_s=Q^k) → Q^s−1,
    Law(B_s | X_s=Q^k) → Law(Q W_(s−1)) in total variation.

The latter is a distributional identity after the tail conditioning, not merely an equality of tail intensities. It transforms the *entire pre-jump record* by lowering its dimension by one and multiplying each reward by Q. In particular it refines the rank tilt of the [two-form tail](https://app.slack.com/archives/C0CR5PHT4LR/p1796942810170099).

Write c_h=(Q^h−1)/(Q−1) and use independent W variables in the following formulas. On the odd tile at fixed central deficiency h, define w_R=Q^h−1, w_L=Q²(Q^(h−1)−1), and

    R_R = Q W_(h−1)+ Q W'_(h−1) − c_h,
    R_L = W_h+ Q² W'_(h−2) − c_h.

The term containing R_L is omitted when h=1. Then for any fixed integer r

    lim_k Q^(2k) Pr(Z>Q^k+r | h)
       = (w_R+w_L)/(Q²−1) + w_R Pr(R_R>r) + w_L Pr(R_L>r).

Thus the two odd-board wings, although equivalent after forgetting and relocating the central cut, have genuinely different residual laws at a fixed rank readout. For example h=2 gives an even rank-one shifted pair on the right, but only a single W_2 on the left. The analogous even formula has background 2(Q^h−1)/(Q²−1) and boundary term 2(Q^h−1)Pr(QW_(h−1)+W'_h−c_h>r), with both zero if h=0.

## Proof of the dimension-lowering transform

Let T be elapsed time on first reaching state one, and write H_s=E[Q^(2T); state one reached]. At s=0,1 it is 0,1 respectively. At s≥2 the geometric holding time J in the two-form recursion has expectation E Q^(2J)=(Q^(2s)−1)/(Q^(2s−2)−1), independently of the first nonzero pair. The two rank-drop probabilities from that pair are (Q+1)/(Q^s+1) and (Q^s−Q)/(Q^s+1). Induction gives

    H_s = (Q^s−1)/(Q−1).

Indeed the recursion after factoring (Q^s−1)/(Q^(2s−2)−1) has numerator (Q+1)H_(s−1)+(Q^s−Q)H_(s−2)=(Q^(2s−2)−1)/(Q−1).

For a path whose arrival time is T<k, the probability of the terminal successful jump Q^k is precisely (Q−1)Q^-2(k−T). Reweight the pre-terminal path by Q^(2T) and restrict it to paths reaching state one. This tilted path has waiting-time failure Q^-2(s−1) when currently at s: the tilt weights each extra step by Q². Its rank-one drop probability is

    E[Q^(2J)] · (Q+1)/(Q^s+1) · H_(s−1)/H_s
       = (Q+1)/(Q^(s−1)+1).

The complementary probability is exactly the rank-two probability in dimension s−1, including its impossibility at s=2. The rank-one reward indicator is unchanged by the tilt (it still has conditional success probability 1/(Q+1)); every nonzero reward in the dropped dimension is smaller by Q. Therefore the tilted path up to state one is literally the unconditioned two-form process in dimension s−1 through absorption, with rewards multiplied by Q. Truncating the tilted finite arrival time by T<k tends to the full law in TV; this gives both assertions. For fixed s the TV error is O_(Q,s)(Q^-γk) for any γ<2, since each of the finitely many tilted holding times has a finite Q^(γJ) moment.

## Assemble the boundary conditionally

For fixed dimension s the pre-terminal part B_s has a moment of order 2+γ for any 0<γ<2 (only dimensions at least two contribute to it). A sum of two independent wings therefore crosses a scale Q^k with one terminal jump at or above k, except for an event o(Q^-2k): two jumps of comparable size cost O(Q^-4k), and with both jumps Q^(k−2) or smaller a fixed fraction of Q^k must come from the light-tailed parts. The case of a single jump at k−1 is also separated by a fixed gap unless the other is comparable. This argument includes Q=2, where *two* jumps at k−1 could otherwise hit the threshold. At a jump of level k the independent other wing keeps its full law, and the transformed pre-terminal record has the TV limit just computed. At levels k+a, a≥1, the gap dwarfs the residual and the masses sum geometrically. For the stationarity formulas condition on the central rank as in the earlier recursion. Scaling a wing by Q multiplies its intensity by Q² and scales its residual by Q. Applying this once to the odd left wing and not to the right gives the two different threshold terms displayed above.

The same conditional argument works with a b-column surplus at the reference cut: use W_h+Q^b W'_(h−b)−c_h, h≥b. A flagged far jump replaces that wing by Q times the wing one dimension smaller, leaving the other input and the central subtraction untouched. This recovers the old even/odd parity return after integrating over the appropriate rectangular rank law, but keeps all rank-and-side information before it is averaged.
