# Rule 172: biased moving marks form a renewal law

Start Rule 172 on an indexed ring of length n from Bernoulli(p) bits, conditioned on no cyclic 00, with 0<p<1 and q=1−p. Count the zeros after the first tick and denote their number by K_n. All these zeros persist and translate at unit speed; only their phase moves. This is the probability counterpart of the [exact ring gap fibers](https://github.com/eliottcassidy2000/math/blob/101b54ecc8606715ec1459143c717b00ae80cb94/research/fermat-rule172-ring-attractor-gap-fibers.md).

**Result.** Let ρ be the positive root of ρ²=pρ+pq, A=p/ρ, and B=pq/ρ²=1−A. Given a moving mark at a specified site, any fixed number of successive gaps converges jointly to independent copies of
[
D=3+2G_B+G_A,
]
where G_r counts failures before the first success, with probabilities (1−r)r^j, and the two geometrics are independent. Let μ=3+2B/(1−B)+A/(1−A) and v=4B/(1−B)^2+A/(1−A)^2. Then K_n/n converges in probability to 1/μ, and (K_n−n/μ)/√n converges in distribution to a normal with variance v/μ³. At p=1/2 the mark density tends to 1/(3+2/φ+φ), where φ is the golden ratio.

## Weight the actual seam before removing the marked root

In the no-00 sector the [forward local rule](https://arxiv.org/html/2002.09362#S4) sends an initial zero at j to j−1 exactly when j−2 is a one. Call j the origin of a moving mark. In a gap of length d between successive origins, the original word can have k suppressed zeros at offsets 2,4,…,2k, with d=3+2k+j and j≥0; it cannot have a later suppressed zero after a longer gap, since that would produce a mark. Charge the left origin to the current gap and the right origin to the next gap. The probability weight of this choice is q^(k+1)p^(d−1−k); the d sites charged to different gaps are disjoint. Thus the exact gap-weight generating function is
[
W(z)=\sum_{d\ge3} w_d z^d = \frac{qp^2z^3}{(1-pz)(1-pqz^2)}.
]
A circle of m>0 marks with one distinguished mark is obtained by choosing a site among n, then composing n into m ordered weighted gaps. Each indexed word with m marks has m choices of the distinguished mark, even if it has spatial symmetry. The unnormalized mass at m is exactly (n/m)[z^n]W(z)^m. At m=0 it is p^n+2·1[2|n](pq)^(n/2) (all ones or alternating). This also proves the formulas for n=1,2.

## Limit and fluctuation

At z_0=1/ρ one has W(z_0)=1 since A+B=1. The joint weight of k,j in a typical gap is qp² z_0³ B^k A^j = (1−A)(1−B) B^k A^j. To justify using this typical gap on a ring, first condition on a mark at a specified site. The total marked weight is [z^n]W/(1−W). Prescribing a finite list of successive lengths d_1,…,d_h multiplies the numerator by the corresponding weights and uses 1/(1−W) for the remaining list, i.e. [z^n](∏ w_(d_i) z^(d_i))/(1−W). The only pole of 1/(1−W) on |z|≤z_0 is the simple pole at z_0: W has nonnegative coefficients and positive coefficients for both powers 3 and 4, so equality in the triangle inequality at a zero requires phase one. Taking the coefficient ratio gives ∏w_(d_i)z_0^(d_i), proving the joint limit. The same argument marks specific k,j instead of d if desired.

For the count law, sum the exact masses with a formal weight u per mark. The bivariate generating function of positive-mark mass is z u W'(z)/(1−u W(z)). For u near 1 (including complex u), the distinguished pole z(u) is simple and satisfies u W(z(u))=1. The singular term is exactly 1/(1−z/z(u)); all other singularities stay outside a common larger circle, so the coefficient is z(u)^(−n) plus an exponentially smaller error uniformly near 1. The zero-mark terms have exponential rates p and √(pq), both strictly smaller than ρ. The conditional moment generating function is therefore (z(1)/z(exp t))^n times 1 plus exponentially small relative error for small complex t. In the logarithmic pole equation t+log E[exp(sD)]=0 with s=log(z(exp t)/z(1)), implicit differentiation gives −s'(0)=1/μ and −s''(0)=v/μ³. Expanding at t=iθ/√n yields the stated Gaussian limit and the same coefficient formula gives mean n/μ+o(1) and variance nv/μ³+o(1).

## Replay and scope

Independently enumerated all 65,534 indexed bit words of widths 1–15. For three exact per-bit weight pairs (1,1), (2,1), (1,3), checked the count mass against n/m times the composition coefficient and the named first-gap mass against the marked-coefficient formula, including the alternating exception: 765 exact coefficient checks. The replay uses the direct forward update with cyclic indices. Conditioning on no 00 is essential; unconditioned rings mostly freeze. The comparison with marked finite prime-fence joins concerns independence only after a specific seam is retained. This gap law does not give a stochastic model for primes, a Rule 30 prize result, or an assertion about Gilbreath.
