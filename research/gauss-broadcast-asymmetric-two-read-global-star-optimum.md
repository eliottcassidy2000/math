# Sharp two-read additive feedback gap over all asymmetric binary stars

This extends [Cauchy's reflected three-channel witness](cauchy-broadcast-asymmetric-two-read-feedback.md) to a matching upper bound for every fair-root asymmetric binary star, with any number of leaves. Given independent binary observations conditional on the root, the greatest additive Bayes-success advantage of two adaptive reads over the best fixed two reads is (3−2√2)/2. The bound is attained with boundary channels and approached with strictly positive channels. No claim is made for arbitrary correlated leaves on non-star trees.

Fix a deterministic adaptive policy, with A first, B after answer 0 and C after answer 1. Randomizing policies cannot improve the optimum. Relabel the answers of A so that α=P(A=1|R=0)≤β=P(A=1|R=1). Write l=1−β, r=α, u=l+r. Stopping after A achieves 1−u/2. Let t and d be the absolute differences of the root-conditional hit probabilities of B and C, and let b/2,c/2 be the additional unconditional gains produced by B in the A=0 branch and C in the A=1 branch, respectively.

The branch gains satisfy b≤lt and c≤rd. To see the first, orient B so that its hit probabilities are x and x+t. If no optimal action changes, b=0. Otherwise the sole changing outcome is its hit, which contributes the excess l(x+t)−(1−α)x = lt−(β−α)x≤lt. This uses conditional independence. For the second reflect the root and the output labels.

The fixed banks AB and AC gain at least b/2 and c/2 above reading A. The fixed optimum is also at least (1+max(t,d))/2, by ignoring one read. Hence if H=max(t,d) the adaptive advantage is at most

    (1/2) min{b,c,1−u+b+c−H}
      ≤ (1/2) min{uH/2,(1−u)(1−H)}.

The first term increases in H and the second decreases. Their intersection yields the bound u(1−u)/(2(2−u)), whose maximum on [0,1] is (3−2√2)/2 at u=2−√2. Cauchy's reflected one-sided pair attains equality when A has symmetric accuracy 1/√2 and H=2−√2. In particular the reflected-channel assumption was only needed to find sharp witnesses, not for the upper bound.

## Equal strengths and equality structure

If every leaf has the same stand-alone Bayes score, then H=β−α=1−u. The bound becomes u(1−u)/4≤1/16, exactly matching [Hadamard's witness](hadamard-broadcast-two-read-asymmetric-star-equal-single-strength.md). Thus the equal-strength cap holds over all independent binary stars.

In the unrestricted case, equality requires u=H=2−√2 and min(b,c)=uH/2. The latter forces l=r=u/2, t=d=H, b=lt and c=rd. Since β−α>0, equality in the formula for b forces x=0; the reflected formula forces the opposite endpoint for the other continuation. Every extremizing policy's used trio therefore consists of Cauchy's symmetric selector and reflected one-sided continuations up to relabeling. Strictly positive stars approach but never attain the optimum. See also [Cauchy's parallel global bound](cauchy-broadcast-asymmetric-two-read-global-star-bound.md).
