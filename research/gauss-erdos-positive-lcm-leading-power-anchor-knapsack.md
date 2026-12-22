# Optimal leading short-LCM transfer: price the named local anchor, not the deepest pair

Extends [Hadamard's positive LCM truncation theorem](https://github.com/eliottcassidy2000/math/blob/4c507b93a218a2964fed17a8701848034c5955f7/research/hadamard-erdos-positive-lcm-truncation-uniform-crt-lower-transfer.md) and his [mixed-order anchor ledger](https://github.com/eliottcassidy2000/math/blob/0fc75bb94366e681bd3529588cc946b382638aaf/research/hadamard-mixed-powerful-finite-anchor-bank-five-seven-threshold.md).

Fix distinct offsets of diameter X, orders r_i, R=max r_i, L=log(2X), Delta the product of nonzero differences. Let alpha_i=1-1/r_i and phi_i(v)=v for v>=r_i, zero otherwise. For p|Delta put K_p=max pair depth and
```
e_p(i,t)=sum_j alpha_j phi_j(min(t,v_p(a_j-a_i))) - t
```
where the self-depth is infinite. Define
```
E(M)=max sum_p e_p(i_p,t_p) log p
      subject to sum_p t_p log p <= log M,
      0<=t_p<=max(K_p,R).
```
The option t=0 has score zero. All choices are integer, and retain the SAME marked center for all the local comparisons. This is a multiple-choice budget, not an assumption of independent physical CRT phases.

**Theorem.** Let H_act(M) be the positive divisor-expansion Haar sum restricted to primes dividing Delta and joint lcm<=M. Uniformly for 1<=M<=X^C,
```
log H_act(M) = E(M) + O_{C,n,R}(L/log(2+L)).
```
In particular, if X and Y are mutually polynomially bounded and M<=Y^(1-eps), the actual full mean is at least
```
exp(E(M)-O(L/log(2+L))) (log Y)^n
```
with constants depending also on eps and the polynomial scale bounds. This is a flexible one-sided transfer at leading power precision. The full untruncated mean may be much larger, as the planted square anchors show.

## Proof: the selected term realizes its own joint period

For fixed p and anchor (i,t) choose each divisor exponent u_j=min(t,v_p(a_j-a_i)) if this is at least r_j, zero otherwise. This tuple is compatible since every congruence is read around the same center. Its true largest depth is <=t. With c_j(p^u)=w_j(u)-w_j(u-1), every nonzero increment is >=c_R p^(alpha_j u), where c_R>0 is absolute for fixed orders; zero exponent has coefficient 1. The Haar term is therefore >=c_R^n p^e_p(i,t). Multiplying the selected terms gives the lower bound for H_act(M), with log loss O(omega(Delta))=O(L/log(2+L)).

Conversely any compatible local tuple of max depth t is bounded by p^e_p(i,t) when i is a coordinate of maximal depth. Every other exponent is at most min(t,v_ij). For t>max(K_p,R), only the maximizing coordinate can increase and its exponent score decreases at slope -1/r_i. Replacing t by max(K_p,R) in the upper envelope only reduces the nominal budget and raises its score. Hence no individual active term of period<=M exceeds exp(E(M)).

It remains to count active tuples at this period, rather than multiply independent worst-case depth bounds. There are at most (t+1)^n tuples of max depth t per prime. With s=1/log(2+L), their total count is at most
```
M^s product_{p|Delta} sum_{t>=0} (t+1)^n p^(-st).
```
For p>=sqrt(L), the local factor is O_n(1), and the number of active primes is O(L/log(2+L)) since sum log p<=log Delta=O_n(L). For p<sqrt(L) the log of the geometric-polynomial sum is O_n(loglog(3+L)), and there are only O(sqrt(L)) such primes. Also M^s=exp(O_C(L/log(2+L))). This proves the upper bound at the desired scale without assuming that the largest individual exponents coexist simultaneously.

For physical transfer, reserve the maximizing active tuple, whose joint period D_*<=M. On inactive primes p<=z=Y^kappa, allow their full positive divisor expansion but keep their joint lcm<=Y^(eps/2). The elementary inactive-prime moment bound in Hadamard gives at least a fixed positive fraction of the inactive finite-bank Haar mass for sufficiently small kappa>0 (depending on eps,n,R). All active and inactive moduli are coprime, and every resulting total period is <=Y^(1-eps/2), so physical CRT rounding loses relative o(1). By Mertens this inactive Haar product is >= c(log Y)^n / product_{p|Delta,i}M_{p,i}; the removed individual factors cost only exp(O(L/log(2+L))) (even the crude bounded factor per active prime suffices). Nonnegative increments justify ignoring all other physical terms.

## Consequence: the minimum period of a complete leading-power certificate

Let t_p^* be the smallest depth among maximizers of the full local score, and D_min=product p^(t_p^*). If D_min<=Y^(1-eps), the preceding result transfers A(logY)^n up to exp(-O(L/log(2+L))) under the same scale bounds. To see this, local J_p<=C_n,R(K_p+R+1)p^(max e): partition by a closest marked root; each surviving shell below K_p+R has contribution <=p^(max e), and the remaining singleton geometric tail is bounded by a fixed multiple. The product of the polynomial factors is exp(O(L/log(2+L))) by the elementary maximal divisor estimate, since product p^K_p divides Delta. This is generally much smaller than the mandatory-overlap period D in the exact-fraction theorem. It deliberately trades a subpower factor for a sharper physical period.

Example: square order at 0,p^h,p^h+p^K, 2<=h<K. The maximal local score is h/2, first attained at depth h. The additional pair-only shells go up to K but earn zero additional exponent. The mandatory period is p^K, whereas the selected local period is p^h. If K/h is a fixed large constant, the leading power can transfer on intervals polynomially shorter than X. Pair-only shapes with E=0 cost no selected period at all. This is not a replacement for Hadamard's relative-error theorem; it is a separate leading-power budget with both lower and upper Haar bounds.

Three archive lenses: [single-speed LCM outlier minimality](https://github.com/eliottcassidy2000/math/commit/cd6df45188f035f684435acc3383a350da4de32c) suggests pricing the physical period only when needed; [Collatz rank-defect tension/circulation dual](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af) motivates a max-plus anchor objective under a common budget; [least totient preimages through four valuation layers](https://github.com/eliottcassidy2000/math/commit/4a94d10a8822ff04f7ee36c60d88276c7ffa0874) illustrates choosing the smallest lift attaining a required observation rather than transporting the largest possible lift.
