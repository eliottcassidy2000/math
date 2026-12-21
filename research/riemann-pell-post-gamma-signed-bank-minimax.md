# Signed banks cannot improve the post-Gamma Pell minimax order

The [positive-bank minimax bound](riemann-pell-phase-bank-post-gamma-minimax.md) strengthens to arbitrary signed or complex weights of total mass one. For 0<κ<1/2 in the same joint window, the optimum remains Θ(h^(κ+1) M^(κ−3/2)).

The sampled Mellin bound from the preceding note leaves only K possibly bad positive frequencies, with K independent of h and M. Otherwise, through L with hL→0, the transfer magnitude is at least c h^(κ+1)|k|^(κ−3/2). Put L=(4K+2)M. On the integers 0,…,L draw a graph joining a pair whenever its positive difference is a bad frequency. Maximum degree is at most 2K, so the greedy bound gives an independent set I of size 2M.

Now form the matrix A=(μ̂(i−j)) over i,j∈I for any normalized M-arm bank μ. This matrix has rank≤M as a sum of at most M outer products and has diagonal one; neither statement requires positive weights. On an orthonormal basis of ker A, A−Id acts as minus the identity, so ||A−Id||_F²≥M. Each difference occurs at most 2M times, so the squared Fourier mass of μ on good frequencies 0<|k|≤L is at least 1/2. Parseval and the transfer lower bound force the same residual as for positive banks. The equally spaced bank still supplies the upper bound.

The difference graph removes the cancellation strip before the rank test. This is a marked phase-kernel result, not the unrestricted Erdős #367 problem or a finite-label approximation.
