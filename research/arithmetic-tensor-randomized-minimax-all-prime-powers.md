# Randomized minimax on every odd prime-power clock

Extend [the prime-square calculation](https://github.com/eliottcassidy2000/math/blob/ef3b7f8e8864bf1c1e3f36b34994fe1cb71599ba/research/arithmetic-tensor-prime-square-randomized-minimax.md) to C_(p^a). Use the same all-frequency equal-cap model. By [weighted one-outlier optimality](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) and finite minimax, we may optimize over randomized one-outlier separations. Symmetrizing by units does not raise the worst expected cost. Let x_i be the probability of separation of order p^i. An order-p^j frequency sees expected cost (Ax)_j, where the symmetric matrix is
```
A[j,i] = c_(i+j−a)  if i+j>a, and 0 otherwise,
c_k = log(t+1) − log[(t^(p^k)+1)/(t^(p^(k−1))+1)] / φ(p^k),
t=m−1.
```
Indeed, after independent uniform unit scaling the order of the character value on the separation is p^max(0,i+j−a), and its primitive phase is uniform. The constants are positive, strictly decreasing in k when m≥3, and all equal to log 2 when m=2 (by the prime-square argument, or averaging the derivative of log(1+t^u)).

Define the positive renewal coefficients
```
u_0 = 1/c_1
u_n = Σ_(h=1)^n [(c_h−c_(h+1))/c_1] u_(n−h)
B = 1/(u_0+...+u_(a−1)).
```
Then the exact optimal expected worst-frequency leakage is B, and x_(a−n)=B u_n is an optimal allocation. To verify, the equation Ax=B·1 in row j becomes Σ_(n=0)^(j−1) c_(j−n)u_n=1; subtract consecutive rows to get the renewal recurrence. In particular x is a probability distribution. Since A is symmetric, x used as a frequency distribution is a matching lower certificate: for any proposed y, max(Ay)≥x^T Ay=B. For m≥3 all u_n are positive, so equality forces every row of Ay equal to B. The reversed triangular linear system then gives y=x, proving uniqueness among unit-symmetrized one-outlier allocations. For m=2 the recurrence assigns all mass to order p^a; this is optimal, without a claim of uniqueness.

All a torsion levels are therefore required by the optimal symmetric pair strategy once m≥3. This is exact expected leakage and does not provide a deterministic integral split with the same vector bounds.
