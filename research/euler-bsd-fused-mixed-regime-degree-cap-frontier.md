# The fused local budget has a clipped frontier when jet depths straddle precision

[The fused trapezoid calculation](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md) gives a common 49% degree ratio at the optimum in the manuscript's regime y_q≥ρ. Its two trapezoid regimes can also be joined in one exact finite-prime frontier. The new regime below does **not** arise from the displayed Chapter 15 value 0.03n+e_n+e_qn/q, which stays above ρ; it matters only for a stronger or different local kernel test. All formulas assume the given fused transfer interface.

Fix kernel fraction c in (0,1), precision ρ>0, and positive named jet depths y_q. Put w_q=log(q)/(q+1) and z_q=(q+1)/L_q. The best linear supporting cut for the trapezoid has the following height and degree coefficients:
```
             A_q (in H)        B_q (in degree)
y_q ≥ ρ      4ρ y_q             4y_q
y_q < ρ      (ρ+y_q)^2          2(ρ+y_q)
```
Here H=Σ w_q A_q z_q², C=cρ Σ w_q z_q, and degree requires B_q z_q≤1. To see the second row's degree, the optimal support line has equal q and Φ weights, intercept ρ+y_q at block scale, and the block power contributes the factor 2h/L_q. The first row comes from the distinct weights with jet intercept 2y_q. In both rows the exact Smith correction vanishes in the fixed-finite-prime large-h limit. Other slopes do not improve the frontier below: on the high-jet side, no admissible slope reduces the required Φ intercept below 2y_q; on the low-jet side no slope reduces it below ρ+y_q. Hence the area-minimizing cut also minimizes the Φ intercept in both regimes.

## Exact height-constrained optimum

Maximize C given H≤H₀ and the degree caps. For any H₀ between zero and the all-capped cost, there is a nonnegative multiplier λ with
```
z_q = min( cρ/(2λ A_q), 1/B_q )
```
and H=H₀. This follows by maximizing each concave quadratic C_q−λ H_q independently; the resulting total H is continuous and strictly decreasing away from the all-capped plateau. At zero height use its limiting interpretation. The breakpoint for a prime is λ_q=cρ B_q/(2A_q): it is c/2 for every high-jet prime, but cρ/(ρ+y_q) for each low-jet prime. Thus under a large height allowance the lowest jets saturate first; the high-jet primes saturate together. Before the first cap, the frontier is C=cρ sqrt(H₀ Σw_q/A_q). A common degree occupancy no longer follows once the jets straddle precision.

## Net-credit optimum

At λ=1 no cap binds since all the breakpoints are <1. The maximizing degree ratio is c/2 for y_q≥ρ and cρ/(ρ+y_q) for y_q<ρ. The latter ranges from c/2 up toward c, never exceeding one. The net maximum is
```
(c² ρ²/4) Σ w_q/A_q.
```
As y_q shrinks below ρ, credit improves but approaches a finite limit rather than diverging like 1/y_q. The reason is that in the low-jet regime the fused forbidden region still has the q-only corner, which sets the intercept of the simplex. This is an exact statement about the relaxed local resource model, not evidence that the needed improved jet criterion exists.
