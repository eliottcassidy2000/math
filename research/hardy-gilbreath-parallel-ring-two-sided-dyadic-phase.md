# The two-sided dyadic phase law for the parallel cap-two ring

In the biased synthetic ring, initially P(1)=p and P(2|even)=θ with 0<p,θ<1. Write q=1−p. At times t=m·2^h±r for fixed positive integer m and fixed r≥0, let n q^t→s. The cold-run law has an exact two-sided description. Put
```
B = 2^popcount(m),    a = [1+(1−2θ)^B]/2,    b = 1−a.
```
An onset run of length t+J has J surviving addresses, and J has geometric mass p q^(J−1). The ring extinction probability tends to exp(−s p q [1−C]), where C is the geometric average of the following cold-run probabilities:

- Before the multiple, t=m·2^h−r: 2^(−min(J,r)) a^max(J−r,0).
- After the multiple, t=m·2^h+r: the probability that r iterated adjacent differences of J+r iid bits (0 with probability a) are all zero. Equivalently this is
```
2^(−J) ∑_{deg f<J} (2a−1)^wt((1+X)^r f),
```
where f ranges over binary polynomials and the zero polynomial contributes 1.

At r=0 this is a^J on both sides. At θ≠1/2 and any r>0, the post-multiple geometric average is strictly between the fair average and the r=0 average. Indeed the Fourier sum has positive nonzero terms, so is above 2^(−J). Fixing the first r inputs leaves at most probability a^J to pass every remaining check, since each successive check forces one fresh bit. Strictness for the averaged upper bound follows already at J=1.

## Proof from marked endpoints

On a named even entrance run the hot bit updates by adjacent XOR, so its time-t stencil is (1+X)^t. Let L=2^h. The mL stencil is (1+X^L)^m, with B active columns by the binomial formula in characteristic two. Each endpoint parity is the XOR of B iid θ-bits and hence is zero with probability a. For a fixed finite number of output positions, endpoint translates are disjoint once L exceeds the window; the endpoint parities are then iid.

After the multiple, multiply the endpoint stencil by (1+X)^r. This is literally r differences of the independent endpoint parities. The Fourier expression is the indicator of the all-zero output expanded over all subset tests. Before the multiple, apply r additional differences to the surviving word: this returns the independent endpoint parities. The first min(r,J) surviving marks are asymptotically fair even after every endpoint input is fixed. To see this use [Parmenides's repeated-block argument](https://github.com/eliottcassidy2000/abstract-structures/blob/83c0c2d4536d9b8ea96df13d1eed6d9c267157ae/abstract-concepts/gilbreath-parallel-ring-all-fixed-pre-dyadic-phases.md): for a nonzero test f of degree <r, the stencil (1+X)^(mL−r)f below X^L agrees with the power series f/(1+X)^r, because the constant coefficient of (1+X^L)^m is one. The fixed nonzero short block therefore repeats Ω(L) times, unaffected by fixing O(BJ) marked endpoint inputs. Each nontrivial conditional bias tends to zero. The first r marks and their r-th differences determine the whole surviving vector, proving the cold probability above. The bounded geometric tail and [Littlewood's guarded-block Poisson argument](https://github.com/eliottcassidy2000/math/blob/97a5b5a978a350cdd6e9a4920efc6b700040b3a3/research/littlewood-gilbreath-parallel-ring-hot-cluster-clock.md) then give the ring limit.

## An exact one-step ambiguity

For r=1 the cold-run averages are
```
C_before = p / [2(1−q a)],
C_after = p [a²/(1−q a) + b²/(1−q b)].
```
Their difference (after minus before) has the sign of (a−1/2)[2(a−1/2)−q b]. Besides the fair case, the averages coincide exactly when a=(1+q)/(2+q). In particular at the seminar's parameters p=1/3, θ=1/4, and m=1, a=5/8, each extinction intensity is 10s/63 **both before and after** 2^h. But the next-step hot survival differs: the pre-multiple run moves to the ungapped endpoint phase, and the post-multiple run moves to r=2, whose cold average is strictly smaller. At the updated scale s q, the post-multiple has strictly more surviving hot runs. Thus even the exact extinction probability at a time fails to identify its persistence law.

This treats fixed synthetic phases and arbitrary iid entrance bias. It does not identify the entrance law of actual prime gaps.