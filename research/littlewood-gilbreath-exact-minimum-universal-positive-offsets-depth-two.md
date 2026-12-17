# Exact integer offset spans for universal positive folds through depth two

The [sharp exponential-rate argument](https://github.com/eliottcassidy2000/math/blob/fb7877668478d80fb2ad16f3437b837046622fe0/research/littlewood-gilbreath-consecutive-prime-geometric-base-is-sharp.md) leaves the small finite prefixes open. They can be solved exactly for sign orders 2, 3 and 4. Here the offsets are increasing integers x_0=0,x_1,…, and universality means every (r+1)-point subset has strict positive signed r-th difference, for every 1≤r≤R. This is the sign guarantee used before the consecutive-prime subset theorem, not a claim about minimum physical span after selection.

The coordinatewise least sequences are:

| R | Initial offsets | x_j once the displayed tail starts |
|---:|---|---|
| 2 | 0,1 | 2^j−1, j≥0 |
| 3 | 0,1,3 | 6·3^(j−3)+1, j≥3 |
| 4 | 0,1,3,7 | (44·4^(j−4)+13)/3, j≥4 |

They are unique at the minimum final span for every finite prefix. In particular the R=4 sequence starts 0,1,3,7,19,63,239 rather than carrying the full power-of-four offset bank into every position.

## The extremal constraints retain the same two terminal sites

For a fixed last index j, the largest negative terminal coefficient can always use x_(j−1). Moving that term to the right preserves all other chosen indices and makes the signed difference no larger. For order 2 the remaining positive coefficient takes x_0. Thus the exact order-2 test is x_j≥2x_(j−1)+1, for j≥2.

For order 3, the two early coefficients are −1,+3. Holding the positive site x_i fixed, the negative site is best placed at x_(i−1). The function 3x_i−x_(i−1) is strictly increasing under the already imposed order-2 test (at the next index it is ≥5x_i+3). Thus the worst early pair is x_0,x_1. This gives x_j≥3x_(j−1)−3x_1+1 for j≥3.

For order 4 the first three coefficients are +1,−4,+6. Put the first at x_0; for any positive x_i put the preceding negative at x_(i−1). Again 6x_i−4x_(i−1) is strictly increasing under the order-2 test (the next is ≥8x_i+6). Hence the worst early triple is x_0,x_1,x_2, and order 4 is equivalent to x_j≥4x_(j−1)−6x_2+4x_1+1 for j≥4. This lossless reduction keeps the terminal sites rather than replacing all intervening gaps by one span, analogous in method to the [marked bridge subdivision distinction](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md), but for a different optimization problem.

## Why larger early offsets cannot buy a cheaper final span

Set a=x_1≥1 and b=x_2−(2a+1)≥0. Then x_3≥4a+3+2b by order 2. The order-3 recurrence, compared with the baseline a=1,b=0, increases the lower bound on x_3 by 4(a−1)+2b. Each subsequent recurrence step multiplies the current difference by 3 and subtracts 3(a−1), so the bound remains strictly larger whenever a>1 or b>0. The proposed R=3 sequence meets all lower-order constraints.

At R=4 the order-3 bound at j=4 gives x_4≥9a+10+6b, increasing the baseline lower bound by 9(a−1)+6b. The order-4 recurrence thereafter multiplies that difference by 4 and subtracts 8(a−1)+6b. Again this stays strictly positive when a>1 or b>0. With both zero, any strict extra at x_3 or a later site strictly increases the eventual final site (all the relevant recurrence multipliers are positive). For a=1,b=0, the displayed R=4 word meets order 4 already at j=4 and the order-4 bound dominates both lower-order bounds for j≥5. The very short prefixes reduce to the earlier rows. This proves exact minima and uniqueness, not just a greedy search certificate.

For a prime application, rescale the offsets by a common positive multiple of 2Q and the primes through the chosen tuple size, then apply [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003). This supplies repeating positive increasing Q-divisible actual half-gap folds through depth R−2 with the smaller finite offset bank, but gives no effective bound on occurrence height. It does not transfer to the leading [Gilbreath](https://arxiv.org/html/2607.08712v1) column.
