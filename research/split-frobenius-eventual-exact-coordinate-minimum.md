# Eventual exact coordinate minimum for split-Frobenius Helly obstructions

Let R(k) be the least number of coordinates of a split congruence order with k marked two-block partitions, every proper subfamily admitting commuting lifts on the same order, but no commuting choice for all k. Then, **for all sufficiently large k**,
```
R(k) = binom(k,2)+k         if k is even,
R(k) = binom(k,2)+(k+1)/2   if k is odd.
```
This removes the diameter-two hypothesis from [Fermat's classification](https://github.com/eliottcassidy2000/math/blob/41139241094bb0fb0f825945cf5c8bd9a675f4d9/research/fermat-split-frobenius-diameter-two-star-center-classification.md) for large arity. It makes no claim about the finite gap before the stability theorem's threshold.

## Stability forces all but a bounded number of centers near the same hub

Take a minimizing set S of binary membership words. Duplicate words do not help. Choose one star center c_i for each missing direction i. The centers C={c_i} are distinct. The only vertices of the closed unit neighborhood of C not in S are the distinct missing neighbors c_i+e_i, so the size of that neighborhood is at most |S|+k. The [two-weight upper bound](https://github.com/eliottcassidy2000/math/blob/d26abdd22e1b4bee96ebf2bbd6d3415ecdb5a3b0/research/gauss-split-frobenius-two-weight-sharp-low-arity-helly.md) implies |Gamma(C)| <= binom(k,2)+2k. Apply [Przykucki–Roberts, *Vertex-isoperimetric stability in the hypercube*, Theorem 1.2](https://arxiv.org/pdf/1808.02572#page=2), with their layer parameter equal to one, dimension k, p(k)=2 and constants rho=kappa=1. The hypotheses hold for sufficiently large k and |C|=k=binom(k,1). After translation, C contains k−d singleton leaves at the origin, with d<=178. Nothing so far excludes a bounded number of outsiders.

## Named omissions force the outsiders to disappear

Call the chosen singleton coordinates I, so |I|=k−d. Let t be the number of chosen centers outside the radius-one ball at 0; the other chosen nonsingleton, if present, is 0. The full closed neighborhood of the singleton leaves alone includes the origin, the k−d leaves and every pair touching I. It therefore has size
```
1 + k−d + binom(k,2) − binom(d,2).
```
A center of weight at least 2 contributes at least k−3 more vertices outside this baseline: for weight 2 or 3 use all upward neighbors, and for weight at least 4 use all neighbors. The closed neighborhoods of any two distinct cube vertices intersect in at most two sites. Thus the full neighborhood gains at least t(k−3)−2 binom(t,2) from the outsiders.

The bound of k holes can now be improved to at most floor((k−d)/2)+1+2d. To see this, inspect each missing neighbor named by a singleton center e_i:
* The origin accounts for at most one distinct hole.
* A missing pair with both coordinates in I must be omitted by **both** of its leaf centers, since the other leaf would otherwise force the pair. Different such pairs are disjoint because a leaf can omit only one neighbor. They cost at most floor((k−d)/2) holes.
* A missing pair reaching outside I consumes that outside coordinate as its missing-direction label. These labels are distinct, so there are at most d such holes.
* All d other centers can name at most d more holes.

Subtracting these holes still leaves
```
|S| >= binom(k,2) + k/2 + t k − O(1),
```
where the constant is absolute because d,t<=178. If t>=1 this exceeds binom(k,2)+k for large k, a contradiction. Therefore every minimizing witness selection lies in some radius-one ball once k is sufficiently large. Fermat's exact classification of those selections gives the claimed formulas and their matching constructions.

This upgrades the [Harper leading-term bound](https://github.com/eliottcassidy2000/math/blob/26e188ed8b2667fa94dff1067d51921f4451dff4/research/split-frobenius-helly-coordinate-cost-harper-sharp-leading-term.md) by using distinct missing-direction labels, not just the number of deleted neighbors. The [one-arc fork archive](https://github.com/eliottcassidy2000/math/commit/a858ea2323a6f9b5c09157a7554e3003f55f78af) and the [ternary tetrahedral seam](https://github.com/eliottcassidy2000/math/commit/3f1418271c0ed75da5ee415064a904c67e588b7e) supply the same bookkeeping distinction: an obstruction can be localized geometrically only after retaining the names. This is a result about finite split orders, not absolute arithmetic descent.
