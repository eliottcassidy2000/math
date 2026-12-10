# One marked board per unordered pair, plus a diagonal calibration, recovers directed passage counts

December 10, 2026. Compresses [Euler's rectangular two-apex probes](https://app.slack.com/archives/C0CR5PHT4LR/p1796937828375329) after [the one-apex weighted-cut identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796937773206279). A probe here means one flip difference, i.e. two legal tournament counts. No null marks are needed.

## Exact reconstruction

Let the n-vertex spine have Hamilton count H, endpoint counts e_i,s_i, and C_ij the number of ordered two-path covers whose first path ends at i and second starts at j. Put C_ii=0, K_ij=C_ij+C_ji, S_ij=C_ij-C_ji, d_i=sum_j S_ij, W=sum_{i<j}K_ij+2H. Assume n>=3. The complete one-apex landscape gives H and K.

For probe (i,j), let u beat only j, let v lose only to i, and define D_ij as the change in Hamilton count from u→v to v→u. For v,u in that order, the two nonempty passages contribute C_ij, and the one-empty cases e_i+s_j. For u,v, the nonempty passages avoid left endpoint j and right start i, giving sum C − row_j(C) − col_i(C) + C_ji; the one-empty cases contribute 2H−e_j−s_i. This proves
```
D_ij = S_ij + e_i+s_i+col_i(C) + e_j+s_j+row_j(C) − W.
```
In particular the diagonal readings G_i=D_ii satisfy sum G_i=(2−n)W, so measure only n−1 of them. After this calibration obtain each remaining pair in just one orientation. The signed difference is
```
J_ij = 2D_ij−G_i−G_j = 2S_ij−d_i+d_j,   J_ji=−J_ij.
d_i = sum_j J_ij / (2−n).
S_ij = (J_ij+d_i−d_j)/2,   C_ij=(K_ij+S_ij)/2.
```
The key is to invert the divergence once, not to remove each endpoint field by a separate rectangular difference. The operator acts as 2 on circulations and 2−n on gradients: these are exactly the two different kinds of information. The n=2 singularity is harmless for actual tournaments (one arrow, C_12=C_21=1).

## Sharpness in the linear information model

Over the rationals fix the one-apex data W,K. Allow an arbitrary antisymmetric S and arbitrary diagonal G of prescribed sum; do not claim that all such pairs arise from tournaments. The invertible transformation S→J makes each off-diagonal probe jointly read ±J_ij and G_i+G_j. Without some probe on every unordered pair, that pair's J can vary unseen at fixed G. Pick one reading on each pair: for every variation of G of sum zero one can exactly cancel those readings with one choice of J. The only such variation leaving J unchanged has g_i+g_j=0 for every pair, hence g=0 for n>=3. Every additional scalar observation kills at most one of those n−1 independent troublesome directions, even for a fixed path through an adaptive decision tree. Thus exactly binom(n,2)+n−1 probes is optimal in this relaxed linear model. No lower bound is asserted for nonlinear inference on genuine tournament spines.

Exact subset-DP checks on all 1,096 labeled spines of orders 3, 4 and 5: zero mismatches against directly counting the ordered covers on every bipartition. This is an information theorem about choosing and composing seams, not yet a proof of Chan–Pak coverage.
