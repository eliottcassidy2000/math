# Rule 180: collisions at the minimum seam have a different Poisson scale

Start from a uniformly chosen binary row on an (n)-site ring in the moving-coordinate Rule 180 model. Use the marked Pascal chains of the [cyclic decomposition](https://github.com/eliottcassidy2000/math/blob/4e1eb188bd338069465179e823ecb0844f1d2c88/research/weil-rule180-cyclic-run-parity-transient.md). Use the empty start set in the alternating and all-one sectors. Mark starts of chains of length at least (B). The minimum clockwise gap between starts is (s=2B+1).

Let (N_u) count directed clockwise pairs of starts at distance (s+u), for fixed $u\ge0$. If $B\to\infty$ along integers and $n4^{-B}\to\lambda\in(0,\infty)$, then for every fixed (U), $N_0,\ldots,N_U$ converge jointly to independent Poisson variables of means
$$
 \mu_u=\frac{\lambda}{18}\bigl(2+(-1/2)^u\bigr).
$$
In particular the first eligible gap has limiting mean $\lambda/6$, versus $\lambda/9$ for the independent-start estimate; the next has mean $\lambda/12$. The shortest clockwise gap exceeds (s+U) with limiting probability
$$
 \exp\!\left[-\lambda\left(\frac{U+1}{9}+\frac{1-(-1/2)^{U+1}}{27}\right)\right].
$$
The convention for fewer than two starts is an infinite shortest gap. This is a different scale from the [macroscopic marked-start Poisson limit](https://github.com/eliottcassidy2000/math/blob/ad3e0f518672246b4bb644bd853aede4bb0ccdad/research/heraclitus-rule180-marked-poisson-locations.md), where (n2^{-B}) stays bounded. Here even the *mean* number of individual starts grows on the order of the square root of the ring size.

## Exact kernel
The block series from the macroscopic law are (A=2z^3/((1-z)(1-2z^2))) for all blocks and (H_B=2^Bz^s/((1-z)(1-2z^2))) for admissible starting blocks. Their quotient simplifies:
$$
 \frac{H_B}{1-A}=\frac{2^Bz^s}{(1-2z)(1+z)}.
$$
The single-gap kernel is (K_B(d)=0) for (d<s) and (K_B(s+v)=2^{-B}(1/3+(-1/2)^v/6)) for $v\ge0$. By fixing starts first, multiply this kernel over consecutive circular gaps to get the joint probability. Thus (\mathbb E N_u=nK_B(s+u)K_B(n-s-u)\to\mu_u). For (n>2(s+U)), each of these pairs is consecutive in the long-start set: there is no room to fit two gaps of size at least (s) into (s+u) once (B) is large.

## Joint moments, including shared starts
In a fixed mixed falling-factorial moment of total order (m), each slot specifies one distinct pair; the same pair cannot appear in bins of different (u). The tuples with every two left endpoints more than (L=\lceil 20\log_2 n\rceil) apart circularly number (n^m+O_m(n^{m-1}L)). Their internal gaps are exactly (s+u); the intervening gaps exceed (L-s-U). The kernel at each intervening gap is (2^{-B}(1/3+o(1))) uniformly, so these tuples give the product of the limiting means. The remaining tuples with all (2m) starts distinct contribute (O_m(n^{m-1}L2^{-2mB})=o(1)) by the uniform kernel bound.

For a positive-probability tuple with repeated vertices, two distinct outgoing endpoints at one vertex would be at most (U<s) apart. The same applies to incoming endpoints. A directed cycle cannot occur because at most (m) clockwise jumps of length at most (s+U) cannot wrap around the ring for large (n). Thus the selected-pair graph is a union of (q<m) directed paths with (m+q) vertices. For each path type and fixed slot-bin labels there are (O_m(n^q)) placements; the joint-start product is (O_m(2^{-(m+q)B})). Their contribution is (O_m(n^{(q-m)/2})=o(1)). This proves convergence of every mixed factorial moment. The independent Poisson distribution is moment-determinate, which gives the joint limit and the zero-count formula above.

## Replay and scope
Directly decode the run-parity markers of all 131,056 binary rows at sizes 4 through 16. For each size, threshold 1 through 4, and nonzero gap (d), count rows having qualifying starts at both 0 and (d). All 468 counts equal the product of the two integer coefficient counts (2^d K_B(d)) and (2^{n-d}K_B(n-d)), including forbidden gaps.

The analogue for prime-derived Gilbreath arrays is a testable distinction, not a transfer theorem: a count of individual cooling seams is not yet a count of two nearly touching seams. A short-return correction can survive at the collision scale even when well-separated starts obey a Poisson limit. No independent-block law has been shown for actual prime-derived seams. This calculation is about uniform finite Rule 180 rings, not the Rule 30 single-seed center, and does not solve a prize.
