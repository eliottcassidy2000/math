# The balanced slab refresh mixes in two steps: exact TV constants

[Euclid's matching-refresh spectrum](https://github.com/eliottcassidy2000/math/blob/338300f4235c805617df5ee52de8cde8bb67ca1e/research/euclid-balanced-slab-matching-exact-spectrum.md) and [Heraclitus's quadratic extremizer](https://github.com/eliottcassidy2000/math/blob/d33b181bc50c5239668b2598d63810f916f2bcdf/research/heraclitus-balanced-slice-even-quadratic-sharp-support.md) isolate the second Johnson layer. That layer determines the exact late relaxation of the same refresh experiment, from a fixed balanced word.

Let W on m-subsets of 2m names choose a uniform perfect matching from the selected side to the complement and then choose a fair independent endpoint of each pair. Let π be uniform and X a fixed starting word. Write Φ,φ for the standard normal distribution and density. Then
    TV(W(X,·),π) → 2[Φ(√(2 log 2))−Φ(√(log 2))],
    TV(W^t(X,·),π) ∼ 2^(1−t) φ(1) m^(1−t)  for every fixed t≥2.
In particular one step remains macroscopically biased, while two have error asymptotic to φ(1)/(2m). This is a refresh of an exactly balanced Boolean lane, not a distribution claim about prime gaps.

## First refresh is a different variance clock

Both laws are uniform conditional on k=|X∩Y|. Under W the k-law is binomial (m,1/2); under π it is C(m,k)^2/C(2m,m). With z=(k−m/2)/√v and v=m²/[4(2m−1)], the latter has unit limiting variance while the former has limiting variance two. Stirling expansion on each fixed centered √m-window gives the two Gaussian densities uniformly after dividing probabilities by lattice spacing. Outside expanding centered windows the variance bounds give vanishing tails. The scaled discrete L¹ difference consequently tends to the L¹ difference of the normals; they cross at z=±√(2 log 2). Integration gives the stated limit. Conditional uniformity makes this exactly the TV of the labeled words, not merely a lower bound from their overlap.

## Second and later refreshes: the quadratic mode

Use Euclid's eigenvalue λ_(2r)=binom(2r,r)/[4^r binom(m,r)] and zero eigenvalues at odd levels. Let D_j=binom(2m,j)−binom(2m,j−1) be the dimension of Johnson layer j, by the containment filtration. At level two,
    D₂=m(2m−3),  λ₂=1/(2m),
and its normalized zonal polynomial at a fixed X is
    Q₂(k)=[(k−m/2)²−v]/[(m/2)²−v].
The numerator is even in k−m/2 and orthogonal to constants and the first layer under the hypergeometric overlap law; its normalization is Q₂(m)=1. Equivalently the normalized projection kernel depends only on k and is the unique orthogonal quadratic with that normalization. Transitivity makes its diagonal D₂. Thus the leading density difference after t refreshes is D₂λ₂^t Q₂; orthogonality gives the squared L² norm of the remaining density modes as Σ_(r≥2)D_(2r)λ_(2r)^(2t).

For t=2, since D_(2r)≤(2m)_(2r)/(2r)!≤4^r(m)_r²/(2r)!, one gets
    D_(2r)λ_(2r)^4 ≤ [binom(2r,r)^3/64^r] / binom(m,r)^2
                    ≤ 1/binom(m,r)^2.
Summing r=2 separately and 3≤r≤m/2 together gives O(m^−4); for t>2 the remainder is still smaller by the factor λ₄^(2t−4)=O(m^(−4t+8)). Its L¹ norm is therefore negligible compared with m^(1−t). Under π, (k−m/2)/√v tends to the standard normal, with bounded fourth moments (the hypergeometric falling-factorial moments give this directly). Hence E|z²−1|→4φ(1). Finally D₂v/[(m/2)²−v]=D₂/(2m−2)~m, which yields the constant after division by two for total variation.

## Independent moderate-size formula

The exact overlap transition matrix needed for replays has a small hypergeometric description. At a starting state with overlap k with X, a random matching across the current cut gives A pairs with both endpoints in X, and exactly A pairs with neither in X. Here A is Hypergeom(m,m−k,k), counting how many of the k inside-X names on the current selected shore are paired to ones in the other shore. Given A, the next overlap is A+Bin(m−2A,1/2). Iterating this (m+1)-state matrix reproduces both scales without enumerating the slice. It preserves the visible overlap and gives the true labeled TV by symmetry, but does not retain the individual pairing marks or prime adjacency.
