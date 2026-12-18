# A rotation metric gives the exact Lipschitz-regularized seam error

The [unregularized scalar-height law](https://github.com/eliottcassidy2000/math/blob/5d2840d84df2c580610e063affb38df05fa96d30/research/weil-two-frobenius-clocks-sharp-approximate-scalar-height.md) allows arbitrarily small return error via high frequencies. Here is an exact finite-tolerance test after charging regularity, in a named slice of that model: the p-clock is exact, and the q-clock has constant charge equal to the common drift. The marked p-list need not be constant. This gives a sharp positive optimum for every finite Lipschitz budget whenever its centered primitive is nonconstant.

Subtract the common drift. Set a=log p, b=log q, X=R/(ma Z), let x_i=ia be its marks, and let u_i be their centered p-primitive values. By the [exact first-clock normalization](https://github.com/eliottcassidy2000/math/blob/26bcbcdc79b29f6e39d384fedad210b69c0292e4/research/absolute-shtuka-two-clock-scalar-height-rigidity.md), every continuous cocycle with exact p-charge is a coboundary of a potential B(x,y) whose restriction on each vertical mark is u_i. Impose the uniform horizontal Lipschitz bound L on B for the circle distance d. Average B over the n horizontal q-marks to get U(x). It still has Lipschitz bound L and U(x_i)=u_i. Since the q-return permutes its own marks cyclically, a uniform second-seam error at most ε gives |U(x+b)−U(x)|<=ε. Conversely any such U gives the required potential B(x,y)=U(x). Thus no general two-variable potential can improve on the one-variable optimum in this slice.

## Necessary and sufficient metric

For ε>=0 put

    D_(L,ε)(x,y) = inf_(k∈Z) [ L d(x+kb,y) + |k| ε ].

It is a translation-invariant pseudometric by the triangle inequality and addition of k indices. A function is 1-Lipschitz for D exactly when it is L-Lipschitz for d and its jump under translation by b is at most ε: one direction uses k=0,±1, and the other telescopes translations and then uses ordinary Lipschitz regularity. It follows that the prescribed marks extend if and only if

    |u_i−u_j| <= D_(L,ε)(x_i,x_j) for all pairs.

Sufficiency is explicit: take U(x)=min_i [u_i+D_(L,ε)(x_i,x)], the usual Lipschitz extension by cones. Assuming the ordinary L-Lipschitz feasibility at the marks, the sharp error is therefore

    sup_(i,j, k!=0) (|u_i−u_j| − L d(x_i+kb,x_j))_+ / |k|.

If the u_i are nonconstant, density supplies some strictly positive term for every finite L. To certify a proposed positive lower value ε₀ or find the exact maximum once such a witness is known, only |k|<=osc(u)/ε₀ need be inspected. Thus the threshold is an attained exact finite search once there is one positive witness. As L→∞ the optimum tends to zero, since no nonzero k maps distinct rationally spaced marks to one another and only finitely many k can contribute above any fixed positive target.

## The 2–3, two-mark example

Take p=2,q=3,m=2, u=(0,1), and the smallest feasible L=1/log 2. For the two marks the |k|=1 and |k|=2 tests both give log₂(4/3): the first uses d(b,a)=log(3/2), and the second uses d(2b,a)=log(9/8). All |k|>=3 cost at most 1/3. So the exact optimum is log₂(4/3), even though the unregularized infimum is zero. Here 4/3 comes from two actual marked return offsets, rather than being inserted as a numerical analogy.

This gives a solvable metric version of the [uniform return-error program](https://github.com/eliottcassidy2000/math/blob/be4c19226ab706c057dce8b6dd25d16ddb914298/research/absolute-shtuka-two-clock-exact-uniform-scalar-error.md) in the stated slice. The [coupled-clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md) retains the translation count k; the [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) prices short spatial motion; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes this regularized bound from unrestricted approximation. No global height/product inequality follows from the finite model.
