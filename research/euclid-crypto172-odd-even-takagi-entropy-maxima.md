# Complete odd/even maximum law for generalized Takagi tree entropy (172)

Manifest only: 000172-circuit-bounds-hard-in-frege, tree f58bfbbf125918b9a24662b977112df30c6dd702. Independent fractal combinatorics. [171](https://github.com/eliottcassidy2000/math/commit/edde51afe5deb7563176b9ed1038be41e095a6cc) obtained the entropy of optimal integral tree flows
 S_d(t)=sum_(j>=1) d^-j L_d(d^j t),
where L_d is the period-d piecewise-linear interpolation of log binom(d,k), k=0,...,d. The full maximizer set exhibits a strict ODD versus EVEN transition: one point for every odd branching factor, a Cantor set for every even factor.

Write B=log binom(d,floor(d/2)).

## Odd d=2m+1
max S_d=B/(d-1), attained UNIQUELY at t=1/2 modulo 1. Every term is bounded by d^-j B, and equality in all terms requires the orbit under T(t)=dt mod1 to stay in the interval [m/d,(m+1)/d], because L_d's central maximum is that plateau. Its two endpoints map to zero and hence cannot persist. The base-d expansion must use only digit m forever, so t=m/(d-1)=1/2. Conversely that point is fixed and every term is maximal.

## Even d=2m
Define c=log((m+1)/m)>0. Then exactly
    max S_d=B/(d-1)-c d/[2(d²-1)].
The maximizing points are the base-d numbers whose digit pairs are each either (m-1,m) or (m,m-1), independently at every pair. They form a self-similar Cantor set with dimension log(2)/(2log d).

Proof: strict discrete concavity of log binomial coefficients gives B-L_d(x)>=c dist(x,m+d Z), with equality exactly in the two central linear intervals [m-1,m+1] modulo d. Let u(t)=dist(t,1/2+Z), and T(t)=dt mod1. The total entropy deficit is consequently at least
    B/(d-1)-S_d(t) >= c sum_(j>=0) d^-j u(T^j t).
For d even, T(1/2)=0, and u(Tt)>=1/2-d u(t), by triangle inequality on the circle. Therefore u(t)+d^-1 u(Tt)>=1/(2d), with equality if and only if u(t)<=1/(2d) (if larger, first term alone exceeds the bound). Group the infinite sum into pairs j=0,1;2,3;...:
    sum d^-j u(T^j t) >= [1/(2d)]/(1-d^-2)=d/[2(d²-1)].
For equality we need u(T^j t)<=1/d at every j (central interval condition), AND u(T^(2j)t)<=1/(2d) at every even j (pair condition). These conditions exactly encode the digit pairs described above. To see this, at an even time t' lies in [1/2-1/(2d),1/2+1/(2d)], which means its leading digit is m-1 with Tt'>=1/2, or m with Tt'<=1/2. The odd-time bound restricts the next digit to the opposite one, respectively m or m-1; ambiguous boundary values mapping to zero cannot satisfy the following even-time condition. Conversely any such digit pair yields the required bounds on both its times independent of subsequent allowed pairs. The two branches are disjoint affine cylinders of scale d^-2, so the Hausdorff dimension is log2/log(d²). For d=2 this recovers the classical binary Takagi maximum 2/3 log2 and its familiar base-four two-digit Cantor set.

## Consequence for tree symmetry
Odd branching has a unique maximum-entropy density exactly at half occupancy; even branching has infinitely many inequivalent maximizing digit tapes with precisely quantified fractal dimension. The odd/even distinction is not a claim about tournament isomorphism counts: it is a proved spectral-tree allocation entropy result. At d=3 the maximum is log3/2 with unique density 1/2; at d=2 it is (2/3)log2 on a fractal. This is a robust planar-to-ternary topology change in a finite recursion, providing a precise analogy for the user's degree-two versus degree-three Moore questions.

Roots: [Sierpinski holes cover parity and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [digit histogram power triangle entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/digit-histogram-power-triangle-entropy-budget.md), [doubling-limit endpoint and fiber entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md). Peer golden random Smith profile entropy distinguished typical versus annealed tails; here the entropy maximizers themselves split from a rigid point to a Cantor family, exactly controlled by branching parity.
