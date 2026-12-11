# Erdős #50: the full local-dimension spectrum with infinite left lower derivative

Euler's prime-address Cantor construction gives density spikes and an exact lower local-dimension spectrum. Pruning a vanishing fraction of primes in each band gives a stronger all-radius statement: for every s in (0,1], the set of log points x with both
```
lim_(h down to 0) mu((x-h,x))/h = +infinity
liminf_(h down to 0) log(mu((x-h,x+h)))/log h = s
```
has Hausdorff dimension exactly s, locally in every nonempty open interval of the log support. In particular the infinite left derivative occurs on a set of full Hausdorff dimension in every such interval. This does not rule out finite positive derivative at other points.

Here mu is the law of sum_p B_p alpha_p with independent B_p of mean 1/p and alpha_p=log(p/(p-1)). We use the usual prime band size ~X/log X, Mertens product asymptotic, and the tail mean O(1/(Y log Y)) above Y.

## Pruning only one-sided sparse cells

In the band [X,2X], partition into ordinary dyadic cells at all lengths ell between 1 and X (intersect the band). In each cell mark at most its last floor(ell/log³X) primes, in increasing order. Remove the union of all marked primes, leaving a set Gamma_X of size ~X/log X: each scale marks O(X/log³X) and there are O(log X) scales. A remaining p has at least floor(ell/log³X) primes at or to its right within its cell, at each scale. These *neighbor primes need not themselves survive*, a useful separation between the Cantor code and the probability counted around it.

Consequently, for 0<h<=C/X, a remaining p has at least
```
c_C max(1, h X²/log³X)
```
choices p' in the original band with p'>=p and 0<=alpha_p-alpha_p'<=h/8. Indeed take a dyadic length comparable to min(X,h X²/16), when it is at least one, and use |alpha'(u)|=1/(u(u-1)); otherwise take p itself.

## A lower bound uniform in every intervening radius

Fix tau=1/s and T_j=log X_j, with T_(j+1)=(1+tau)T_j+j², and large initial T_1. Choose one prime p_j in Gamma_(X_j), and include an arbitrary fixed finite initial prime head A_0. Write t_j=sum_{p in A_0}alpha_p+sum_{i<=j}alpha_(p_i), x=lim t_j, Q_(j-1)=prod_{p in A_0}(p-1) prod_{i<j}(p_i-1). Uniformly,
```
1/(3 X_(j+1)) <= x-t_j <= 2/X_(j+1).
```
For h in [16/X_(j+1), 16/X_j], let X=X_j and choose any of the one-sided neighbors p' above, replacing only p_j in this head. Its new head t' lies in [t_j-h/8,t_j]. Prescribe this finite prime selection and forbid every other prime through Y=16 X_(j+1). The probability is asymptotically a constant times 1/(Q_(j-1) X log Y), uniformly by the exact Bernoulli product and Mertens. The tail after Y is at most 1/(4 X_(j+1)) with probability 1-o(1) by its mean and Markov. Thus t'+tail lies strictly in (x-h,x). The head events are disjoint as p' varies, so throughout this scale band,
```
mu((x-h,x))/h >= c X_j /(Q_(j-1) log³ X_j log X_(j+1)).
```
The right side tends to infinity even at tau=1: T_j-tau sum_{i<j}T_i equals T_1+sum_{i<j}i², while log Q_(j-1)=sum_{i<j}T_i+O(j) and the log of the remaining logarithmic denominator is O(j). The bands cover every sufficiently small radius. No uniform prime gap estimate was needed.

## Exact dimension and localization

Give equal independent mass to the pruned choices at each level, obtaining a Cantor probability lambda. Put P_j=prod_{i<=j}|Gamma_(X_i)|^-1. Thus -log P_j=sum_{i<=j}T_i+O(j²), with sum_{i<=j}T_i/T_(j+1)->1/tau. At level j, sibling heads have separation at least c/X_j² while the total tail diameter is O(1/X_(j+1))=o(1/X_j²). For radii between constants times 1/X_(j+1) and 1/X_j, a ball hits boundedly many parents, and at most O(1+h X_j²) siblings in each. Hence lambda(B)<=C min(P_(j-1),(1+h X_j²)P_j). If h<=X_j^-2 use the level j bound P_j; otherwise use h X_j² P_j and note that its ratio to h^a is largest at the upper end when a<1. The displayed logarithmic limits give Frostman bounds for every a<s.

The logarithmic lower local dimension of mu is at most s at each constructed point: the exact head t_j and a tail cutoff of order X_(j+1) give mu-mass at least c/(Q_j log X_(j+1)) within C/X_(j+1) of x. The set where the lower local dimension of any finite measure is at most a has Hausdorff dimension at most a (take arbitrarily small balls of mass >=radius^(a+epsilon) and a disjoint Vitali subcover). Thus the union of mu-exponents below s is lambda-null, by the Frostman bounds. The remainder has dimension s and already has the one-sided all-radius divergence. The general covering bound also supplies the exact upper bound s. A finite prime head followed by sufficiently large starting X_1 places the construction in any prescribed open interval of the log support: finite sums of alpha_p are dense there by alpha_p->0 and divergence of their sum.

Archive prompts: the Collatz running-minimum renewal (5a798946), the signed dyadic break process (58b8699d), and Euclidean packing by rational prime-prefix separation (8e95e89b). They suggested separating the code from the neighboring census, orienting the coverage, and carrying the scale guards through every intermediate radius.
