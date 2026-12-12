# Balanced Collatz inverse collisions can span almost 2^b at b zero steps

The [one-to-three zero classification](https://github.com/eliottcassidy2000/math/blob/8facfcaa88c94e419254dbfb928918cc853f3975/05-knowledge/results/nemenyi_collatz_inverse_sparse_zero_fibers_exact_20261212.md) confined all cancellations to the bottom b−1 binary bits there. This does not extrapolate. We give two explicit higher-budget families: one asymptotically saturates the largest possible ordinary displacement, and the other moves a bit at index 2b−6 with exact Hamming support for every suffix. Neither replaces [Ramanujan's carry saturation theorem](https://github.com/eliottcassidy2000/math/blob/cb394f7651c85bf7b0e8911f8da4beb2d1d06a17/05-knowledge/results/ramanujan_collatz_carry_linear_saturation_last_gap_20261212.md): the constructions require a common carry and optimize the diameter of a fiber, not the number of carries that can be reached.

Let both parity words have a ones and b zeros. In z=x+1 the forward map has multiplier 3^a/2^(a+b) and normalized intercept
\[
S=\sum_{i=0}^{b-1}2^i(2/3)^{j_i},
\]
where j_i counts earlier ones before the i-th zero. Attaching any common suffix gives two sources whose difference is exactly the negative intercept difference (compare their common terminal z). Thus damage can be finite only when the intercept difference is an integer; if it is not, changing finitely many binary bits cannot realize the source difference. In the integer case the canonical terminal carries agree by Ramanujan's interval bound, so the inverse tails beyond the full marked prefix already agree for every common suffix. One can also see there can be no wrap: an integral difference d with |d|<2^(a+b) that wraps the canonical residues would, after shifting both sources by a common multiple of 2^(a+b), exhibit an ordinary pair of opposite signs with the same terminal value. The shortcut map preserves the nonnegative and negative rays separately, which forbids that pair.

## The sharp exponential scale of ordinary displacement

Let \(\Delta(a,b)\) be the maximum ordinary displacement over equal-carry words (zero if there is no nontrivial pair). The general bound
\[
\Delta(a,b)\le \left\lfloor(2^b-1)\left(1-(2/3)^a\right)\right\rfloor\le 2^b-2
\]
holds for b≥1 since each j_i is between zero and a. It is asymptotically sharp on the 2^b scale, uniformly once the odd count reaches a logarithmic threshold. For b≥2 choose t maximal with \(d_t=2\cdot3^{t-1}\le b\), put m=d_t floor(b/d_t), and assume a≥t. Compare the prefixes
\[
0^b1^a,\qquad 0^{b-m}1^t0^m1^{a-t}.
\]
Their intercept difference is
\[
2^{b-m}(2^m-1)(1-(2/3)^t),
\]
an integer: \(3^t\mid 2^m-1\) because \(d_t\mid m\) and \(d_t\) is the order of 2 modulo \(3^t\). Equivalently this follows from the two-sided valuation rule \(v_3(2^m-1)=1+v_3(m)\) for m even. Since m>b/2 and \(3^t>b/2\), with \(\gamma=\log_3(3/2)>0\) this gives
\[
\frac{\Delta(a,b)}{2^b}\ \ge\
(1-2^{-m})(1-(2/3)^t) = 1-O(b^{-\gamma}).
\]
The trivial upper bound and this construction therefore give limit 1 for any growing b with a≥t. In particular the near-maximal displacement needs only O(log b) odd steps if desired. This uses a residue-zero fiber, not equidistribution.

## A collision that reaches well beyond the first b bits

For each b≥5 put t=b−3 and take any a≥t. Compare
\[
A=0^{t+2}1^{t-2}0\,1^{a-t+2},\qquad
B=(10)^{t-1}1\,0000\,1^{a-t}.
\]
Their zero-index lists are respectively t+2 copies of 0 followed by t−2, and \(1,2,\ldots,t-1,t,t,t,t\). With r=4/3 the two intercepts simplify to \(2^{t+2}-1+9r^t\) and \(9r^t-2\). Hence the source for B is the source for A plus \(2^{t+2}+1=2^{b-1}+1\), for **every** common suffix.

There is also an exact binary support. After the initial t+2 zeros in A, the source divided by \(2^{t+2}\) has prefix \(1^{t-2}0\). For a prefix of s ones followed by a zero, iteration of z↦3z/2 shows that \(v_2(x+1)=s\). Consequently
\[
x_A\equiv 2^{2t}-2^{t+2},\qquad
x_B\equiv 2^{2t}+1 \pmod {2^{2t+1}}.
\]
The addition stays within the indicated modulus block, so the only changed positions are bit 0 and bits t+2 through 2t. There are exactly b−3 changed bits and the highest is **2b−6**. At b=5 the highest is bit 4, already beyond the lowest b−1 bits; at b≥6 it is at least b. For a=t this bit is only three indices below the word length a+b. This supplies a linear-in-b lower bound for how far into the source a finite, balanced cancellation can propagate. It does not give a universal upper bound on the highest bit in terms of b alone.

## Replay

Literal shortcut evaluation checked 624 instances of the second family for b=5,…,160 and a−t=0,1,7,20. For each, four ordinary lifts of the canonical source residues verified both prefixes, the same final point, and the stated number and highest position of the changed bits (2,496 paired checks). The affine proof applies also to nonordinary 2-adic suffixes. No statement concerns convergence of Collatz iterates.
