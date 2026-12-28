# Marked matching flip dimension: component polynomial and rare tails

Take a uniform labeled tournament with r individually marked pairs and s individually marked singleton sites. Let J be the dimension of the successful partial matching-flip space, as in [Euler's equality-component characterization](https://github.com/eliottcassidy2000/each-problem/commit/079be24e98c49cc64bf0b4b7676cd833333173ca). Each unforced equality component contributes one dimension. Define G_K(u)=sum over simple graphs F on K named sites of u^(number of connected components of F), including G_0(u)=1. Then

    E[z^J] = Σ_(K=0)^r binom(r,K) 2^(−sK) 4^(−K(r−K)) 8^(−binom(K,2)) G_K(z−1).

This is a probability generating polynomial in an independently sampled labeled tournament, not uniform weighting of unmarked isomorphism classes.

## Why the ordinary graph polynomial appears

Expand z^J by marking a subset of the actual free components, with weight u=z−1 per marked component. Let S be their union with |S|=K. Each singleton contact must fail to distinguish the endpoints of its selected pair (probability 1/2). Every crossing block from S to its complement must allow toggling the selected pair independently (probability 1/4); this excludes equality across the cut but permits forcing the outside site. Inside S only unrestricted blocks and equality blocks are allowed, with probability 1/8 each, independently. Their choices are specified by one ordinary simple equality graph F. Its components are exactly the marked components; the untargeted part outside S is unrestricted. Summing this product yields the formula. Equivalently G_K(u)=K![x^K] exp(u Σ_(j≥1) C_j x^j/j!), where C_j counts connected labeled graphs of order j. These coefficients are given recursively by partitioning a graph according to the component of one specified vertex. At z=2 the formula reduces to Euler's expected count of successful masks; higher coefficients retain their dependence.

## Fixed-dimensional rare tails

For fixed d≥1, as r→∞, uniformly in s≥0,

    Pr(J≥d) ~ binom(r,d) 2^(−sd) 4^(−d(r−d)) 8^(−binom(d,2)).

Moreover conditional on J≥d, with probability tending to one there are exactly d free components and they are all singleton pairs.

Indeed the coefficient of u^d in E[(1+u)^J] is E binom(J,d). Its K=d term is the expression above: the only graph with d components on d sites is edgeless. Bound the counts in the K>d terms by 2^binom(K,2) and write g(K)=K(r−K)+binom(K,2). Compared to the leading term, those terms are at most
    2^binom(d,2) [binom(r,K)/binom(r,d)] 2^(−s(K−d)) 4^(−[g(K)−g(d)]).
For d<K≤r/2, g increases by at least r/2−1 per step, and the binomial quotient grows by at most r per step. Thus this portion is exponentially small in r relative to the leading term. For K>r/2 the exponent gap is Ω(r²), dominating the entire 2^r combinatorial count. The same estimate at d+1 gives E binom(J,d+1)=o(E binom(J,d)). Since binom(J,d)≤(d+1)binom(J,d+1) on J>d, the factorial moment gives the claimed tail. On J=d a nonsingleton component would make the marked union K>d, whose contribution was already negligible.

For example, Pr(J≥1)~r 2^(−s)4^(−(r−1)). At d=2 the leading pair probability is twice the product of the two individual singleton-free probabilities: their shared crossing block must be unrestricted (probability 1/8), not two independent tests of probability 1/4. Hence the limiting rare-tail hierarchy does not come from treating the r singleton marks as independent.

## First correction and the exceptional missing order

Write w_K=binom(r,K) 2^(−sK) 4^(−K(r−K)) 8^(−binom(K,2)). For fixed d≥2 the stronger expansion is
    Pr(J≥d) = w_d + binom(d,2) w_(d+1) + o(w_(d+1)).
For d=1 it is instead w_1+2w_3+o(w_3): the w_2 term is identically zero.

For the K=d+1 polynomial the only relevant graphs are the edgeless graph and the binom(d+1,2) single-edge graphs. The sum of coefficients of z^j for j≥d in (z−1)^(d+1) is 1−(d+1)=−d, while it is 1 in (z−1)^d. Thus the net coefficient is binom(d+1,2)−d=binom(d,2). At d=1, G_2(u)=u²+u and G_3(u)=u³+3u²+4u give 0 and +2 by setting u=−1 and subtracting the constant probability. Terms with larger fixed K, and the whole remaining tail, are exponentially smaller relative to the last retained w_K: use the same g(K) ratio argument as above, with a harmless factor at most 2^K from the sum of absolute coefficients of (z−1)^c. This confirms that the single-component cancellation is exceptional, not a general missing second order.
