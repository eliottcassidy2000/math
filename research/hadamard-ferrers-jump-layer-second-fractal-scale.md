# A second fractal scale inside the Ferrers jump layer

This extends [Euler's jump-layer law](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md), using the [integrated quantile scaling](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md). It concerns the synthetic transport model, not the consecutive-prime boundary.

Put h=(3/8)^n, beta=log_3(8), s=3^(-n)(v+lambda*h) at a fixed interior ternary jump v. Use the exact slope a=1/[2(1+2s)], and write q_±=Q(v±)/8 and b=max(0,-lambda/3). Define the frozen-jump profile

    L(a,b) = (2/a)[q_-^2 - (q_--ab)_+^2 + (q_+-ab)_+^2].

For lambda in a fixed compact set the expansion is

    8^(2n) R = L(a,b) + (1/2) integral over I of
                    sign(lambda+3w) Q(h |lambda+3w|) dw
               + O(h^(2 beta)),
    I = {0<=w<b : aw<q_-} union {w>=b : aw<q_+}.

In particular right on the jump (lambda=0), with J(x)=integral_0^x Q,

    8^(2n) R = 2q_+^2/a + J(3q_+ h/a)/(6h) + O(h^(2 beta)).

Thus even after freezing the jump heights and correcting the exact slope, there is a further sharp h^beta term, and its normalized coefficient does not converge.

Proof. After y=8^(-n)w the exact residual integrand is 4[-aw+Q(v+h(lambda+3w))/8]_+, on bounded support uniformly in bounded lambda. The base-3 to base-8 digit rule on a ternary cell gives Q(v+x)=Q(v+)+Q(x) and Q(v-x)=Q(v-)-Q(x) for small x>0, up to endpoint conventions of measure zero: keep the finite common prefix and reflect the digit tail on the left. This is exact, not a differentiability approximation. The tail has size O(h^beta) by leading-zero scaling. Linearize the positive part in that bounded perturbation: away from the two intervals |q_±-aw|=O(h^beta) it is exactly linear on the fixed half-interval on each side of b. Near their zeros the error is O(h^beta) on total length O(h^beta), including when a zero coincides with the seam. Integrate the frozen piece and its first variation to get the two displayed terms.

For lambda=0, dividing the correction by h^beta gives, up to o(1),

    ((6q_+)^(1+beta)/6) * J(6q_+ h)/(6q_+ h)^(1+beta).

Here replacing a by 1/2 in the argument costs O(s h^beta) before normalization, since the integration endpoint moves O(s) in w and the integrand there is O(h^beta). The quotient J(x)/x^(1+beta) is continuous, positive and multiplicatively 3-periodic. Nonconstancy follows from J(1)=1/9 versus J(2/3)=1/24: equality of the quotients would force (2/3)^(1+beta)=3/8, whereas beta>3/2 gives a strictly smaller value. The phases of 6q_+ (3/8)^n are dense modulo multiplication by powers of 3, since log_3(8) is irrational by unique factorization. Consequently the normalized correction has the whole range of that continuous periodic function, with the displayed scaling factor, as its limit set.

The analytic slope must be kept exactly if the goal is to see this smaller effect: the first slope correction is order 3^(-n), larger than h^beta. The construction uses the same named jump on both sides; aggregating the two tails would erase the signed first variation.
