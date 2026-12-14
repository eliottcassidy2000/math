# Exact coherent Green inversion and cheap integral witnesses

Start with the [arbitrary-window factor-two theorem](https://github.com/eliottcassidy2000/math/blob/348b7387ab7ff31bf7dae575fe4a0bb143ee1c8b/research/erdos600_hall_arbitrary_windows_exact_exit_time_comparison_20261214.md). On a finite set S use column convention for the positive walk P, let a=1+δ, G=(aI−P|_S)^(-1), and set T=max_x ||Ge_x||_1. Two things can be done exactly or cheaply without convexity.

## Green is optimal for sign coherence, and for all deterministic jumps

Call an input coherent if it is nonnegative after the sign modulation (or nonpositive, by global reversal). For f≥0 supported in S let g=(aI−P|_S)f. The full output outside S is nonpositive, with absolute mass sum g−δ||f||_1. Consequently
```
||(aI−P)f||_1 = ||g||_1 + sum g − δ||f||_1
             = 2||g_+||_1 − δ||f||_1.
```
Since f=Gg and G is nonnegative, ||f||_1≤T||g_+||_1. The optimal coherent amplification is therefore exactly T/(2−δT), attained by the Green column at a maximizing start. This addresses only coherent inputs when several walkers can enter one site; replacing a mixed-sign input by its modulus need not preserve convolution error in that case.

For a deterministic jump each site receives from just one predecessor. The reverse triangle inequality now gives entrywise |(aI−P)|f||≤|(aI−P)f|, where the left outer bars mean the absolute value of the output on the nonnegative input |f|. Thus the same formula is exact for **all** inputs on any finite deterministic window. In particular, at δ=0 it is half the longest occupied run length along the jump, allowing holes or many disjoint runs. With a positive δ and longest run length n the lifetime is T=sum_(j=1)^n (1+δ)^(−j), so the same quotient is explicit.

## Rounding a Green column costs window height, not a determinant

Suppose the fixed rational rails are r_i=a_i/b_i reduced, and S⊆[−L,L]^d has n sites. Write R=product_i a_i b_i, so multiplying by R^L clears all occupied slope denominators; all absolute slopes are ≤R^L. Assume a fixed finite nonzero jump support as in the [uniform crossover](https://github.com/eliottcassidy2000/math/blob/8df310e13bec4058c0163e6e61a0bce8a74c656b/research/erdos600_hall_walk_drift_mass_gap_uniform_crossover_20261214.md). Its lifetime bound gives T≤C(1+L)^2 even for nonconvex S, by killing at the bounding box. Also T≥1/a.

Take a maximizing Green column, multiply by A=C₀(a+1)n, and round each coordinate. After division by A, the input error is at most n/(2A), and full output error at most (a+1)n/(2A), since ||aI−P||_1≤a+1. For large absolute C₀ these perturbations leave the norm ratio ≥cT (input at least a fixed fraction of T, output at most a fixed constant). A real checkerboard twist preserves integer coefficients under unmodulation. For a complex twist, first average over global phase: the mean real-part ℓ¹ norm is 2/π times the complex norm, so choose a real component with input mass at least (2/π)T and output no larger than the complex output mass, then round in the original coordinates. The same estimates apply.

Multiply the rounded integer signal by R^L and split its signs. The source masses and target masses become integers at the original addresses. The two shore budgets of either half are at most
```
O( n (1+L)^2 R^(2L) ).
```
Indeed A times T is O(n(1+L)^2) uniformly in δ: for a≤2 use the box bound, for a>2 use T≤1/(a−1). The raw rounding error costs O(n), then the clearing factor and the maximum slope each cost at most R^L. If one half is empty add the same legal atom at any occupied site to both, at no larger exponential cost; both halves have the standard connected tree realization.

Thus every finite, irregular S in an exponent box of radius a sufficiently small constant times log H retains its actual Green lifetime scale within shore budget H. No exact rational Green denominator needs to be cleared: only the slope denominators do. This gives a budgeted route for arbitrary windows, not a classification of their exit times or a proof of Erdős #600.
