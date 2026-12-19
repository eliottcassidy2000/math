# Biased parallel Gilbreath: an exact two-sided dyadic cooling law

Extend the [fair-hot-bit parallel ring clock](https://github.com/eliottcassidy2000/math/blob/97a5b5a978a350cdd6e9a4920efc6b700040b3a3/research/littlewood-gilbreath-parallel-ring-hot-cluster-clock.md). On the synthetic cyclic cap-two board, let each initial site be even independently with probability q in (0,1). Given even, its value is twice a Bernoulli(beta) bit, independently, with beta in (0,1). The other sites are 1. Use the parallel absolute-difference rule. Put tau=2 beta(1−beta), M=2^m and n q^M→lambda in (0,∞).

For each fixed signed time s relative to M, hot-run centers converge to a Poisson process. The intensity changes across the dyadic seam by a nongeometric law. At q=2/3 and beta=1/4, the one-step survival at the seam is **20/27**, not 2/3. In particular the geometric fair clock was not forced by the run-length distribution.

## The marked word on either side of the dyadic time

Let D=1+z be the adjacent XOR operator, with left or right polynomial convention fixed throughout. At time t, an initially even run of length t+J, J≥1, has J eligible hot bits. Their joint Fourier character with test polynomial f of degree less than J has expectation (1−2 beta)^wt(D^t f). This follows by collecting the seed coefficients in the named run; no wrap occurs inside a run with an odd cut.

- At t=M+s, s≥0, D^t=(1+z^M)D^s. For fixed J,s the two endpoint input blocks are disjoint for large M. The eligible word is exactly D^s of J+s independent Bernoulli(tau) bits.
- At t=M−r, r≥1 fixed, the limiting J-word is uniform on the fibers of its r-fold adjacent difference. The readout in that quotient is a vector of max(J−r,0) independent Bernoulli(tau) bits.

To see the second statement, divide f=D^r g+e with deg(e)<r. If e=0, the two nonoverlapping copies in D^M g give weight 2wt(g), so the character is (1−2tau)^wt(g). Otherwise take a fixed power of two R≥r. Over F₂,
```
D^(M−r) e = (∑_(j=0)^(M/R−1) z^(jR)) D^(R−r)e.
```
The factor D^(R−r)e is nonzero of degree less than R, so the supports of those blocks are disjoint. The term D^M g can cancel at most 2J entries. Thus weight is at least M/R−2J and every such character tends to zero. Finite Fourier inversion gives exactly the stated uniform-fiber limit. If r≥J the difference map is understood to have zero-dimensional target.

## Poisson thinning with the dyadic mark kept

At time M+s the onset intensity before testing the hot word is lambda p q^(s+1), p=1−q; conditional on an onset the excess J has law p q^(J−1). Let a_s(J) be the chance that the indicated limiting J-word is nonzero. For s≥0 it is the biased probability that D^s does not annihilate a word of length J+s. For s=−r<0 it is
```
a_(−r)(J) = 1 − 2^(−min(r,J)) (1−tau)^max(J−r,0).
```
The intensity of hot runs is lambda p q^(s+1) Σ_(J≥1) p q^(J−1) a_s(J). In particular the limit of the probability the ring is already binary is the exponential of minus this intensity. To obtain joint lifetimes on any fixed finite time interval, start with its earliest time, condition on the initial run length, use the corresponding word law above, and propagate it by successive adjacent XOR. Vanishing is absorbing. Truncating J leaves a geometrically small error uniformly in M. The independent guard-block Poisson argument from the fair-ring paper applies verbatim: the onset test still uses only the parity pattern, and both the run length and the hot mark lie within the same truncated guard. No-cut rings have probability q^n and vanish in the limit.

At s=0 the live probability per onset is A0=tau/[1−q(1−tau)]. At s=1 it is
```
A1 = 1 − p[(1−tau)²/(1−q(1−tau)) + tau²/(1−q tau)],
```
because the input word of length J+1 has zero adjacent difference exactly when it is constant. The hot population at M+1 is a subset of that at M, so its limiting survival fraction is q A1/A0. With tau=3/8 and q=2/3 one gets A0=9/14, A1=5/7, and qA1/A0=20/27. With tau=1/2 the original geometric thinning returns.

Replay checked 16,320 polynomial characters for M=32,64,128,256 and 1≤r,J≤8, verifying both the exact sparse weight and the stated dense lower bound. The [cap-two fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/c5246758e28ed2217030e478a4886253b640b4f3/abstract-concepts/gilbreath-cyclic-cap-two-marked-parity-fibers.md) and [nondyadic versus dyadic feeder contrast](https://github.com/eliottcassidy2000/math/blob/595361c9d20c2fddd9c95f4232717fa3aa67e1cb/research/erdos-gilbreath-clock-one-below-dyadic-exact-feeder-profile.md) motivate retaining both endpoint lanes. This is a synthetic iid result; the distribution of actual prime gaps is not assumed, and the anchored prime-2 conjecture remains open.
