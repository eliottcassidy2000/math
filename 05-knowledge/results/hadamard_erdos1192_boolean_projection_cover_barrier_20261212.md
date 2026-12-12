# A Boolean projection gives a sharper moment-curve translation lower bound

For the same Erdős #1192 common-moment-curve model, put delta=1/r!, q=1-delta and H(a)=-a log a-(1-a)log(1-a). The [uniform full-splitting intersection estimates](https://github.com/eliottcassidy2000/math/commit/c7fb8473d272e5a6ff4a44a42b5c16db4426b610) imply that a cover by distinct translates needs at least
\[
\left(\frac{1}{2\,D_\delta}-o_r(1)\right)\log p,\qquad
D_\delta=2H(\delta)+2\delta\log\frac{1+\delta}{1-\delta}+\log(1-\delta).
\]
For quartics this is (1.60875...-o(1)) log p, improving 1.014 from the direct Bonferroni truncation. For large fixed r the coefficient is asymptotic to r!/[4 log(r!)]. This witness is useful at r>=4; use the previous sign criterion when that is stronger.

## Build a pointwise minorant from a low-degree projection

Let X_1,...,X_m be the split indicators and K their sum. In an independent Bernoulli(delta) reference model, let Q be the orthogonal projection of 1_(K=0) onto Boolean polynomials of degree at most s. Centered product characters give the explicit formula
\[
 Q(X)=q^m \sum_{|A|\le s}\prod_{i\in A}\frac{\delta-X_i}{q}.
\]
Writing tau=Pr(Bin(m,delta)>s), the same Fourier coefficients give
\[
 Q(0)=1-\tau,\qquad
 \mathbb E_{\rm ind}(Q-\mathbf 1_{K=0})^2=q^m\tau.
\]
Indeed the squared coefficient at level k sums to q^m times the binomial probability of k.

Use P(X)=(1-K)Q(X)^2. On K>=1 it is nonpositive. At K=0 it is at most 1, so P is a pointwise minorant of the uncovered indicator on *every* split pattern, not just the independent model. In that model
\[
 \mathbb E_{\rm ind}P\ \ge\
 q^m\bigl((1-\tau)^2-m\tau\bigr).
\]
Take s=ceil(delta*m+2 sqrt(m log m)). A binomial tail bound makes m*tau=o(1). The certificate therefore keeps essentially all the desired independent main term with evaluation degree 2s+1, about 2 delta m.

## Charge what the comparison actually reads

For real multilinear polynomials on the Boolean cube use the sum of absolute monomial coefficients. This norm is submultiplicative even after reducing X_i^2=X_i. The formula for Q gives
\[
 \|Q\|_1\le q^m\sum_{k\le s}\binom{m}{k}
                       \left(\frac{1+\delta}{q}\right)^k.
\]
For fixed r and m tending to infinity this is bounded by exp(m(log q+H(delta)+delta log((1+delta)/q)+o(1))). Hence \|P\|_1/q^m is at most exp(m(D_delta+o(1))).

The geometric joint-splitting estimate, normalized by p^r, differs from the independent monomial mean by O_r(m^2/sqrt(p)) uniformly for every nonconstant monomial in P. The constant monomial is exact. Therefore the actual mean of this certificate differs from its independent mean by at most O_r(m^2/sqrt(p))*\|P\|_1. For m below the stated logarithmic threshold the error is o(q^m), proving a genuine uncovered point. Quantitatively one can subtract C_r sqrt(log p log log p) from (log p)/(2D_delta) using the displayed choice of s and the fixed-parameter differentiability of entropy.

The gain over ordinary truncated inclusion–exclusion is structural: the square preserves the sign on every input, while the orthogonal projection spends its degrees on the typical binomial range rather than paying for a complete alternating tail.
