# Joint Petersen seams: only one connected deletion, and an exact lowest layer

**PROVED for uniformly chosen minimal marked repairs.** The [nine-clock tree chart](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) identifies these repairs with uniform spanning trees T of KG(6,2). For each of the six symbols i, let S_i be the five duads containing i, and let X_i count tree edges crossing from S_i to the Petersen deletion. The [one-seam law](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) gives its marginal; the joint variables are not independent.

Put e_i=X_i−5, which is the number of excess forest components of the Petersen deletion over one. Then:

- No two named Petersen deletions can both stay connected. For distinct i,j, e_i+e_j≥2, sharply. The probability that *some* deletion stays connected is therefore exactly six times the one-deletion probability, namely 6(2/3)^4(2/5)^5.
- The lowest-degree terms of the *unnormalized* two-deletion polynomial Σ_T x^e_i y^e_j are exactly **209,952(x+y)²**. Thus on the bottom layer the defect is apportioned as Bin(2,1/2) between the two names. The probability of that layer is 128/(3·5⁸).
- For any three distinct names i,j,k, e_i+e_j+e_k≥4, sharply.
- The sum of all six crossing counts is 56, since each of the 14 tree edges has four distinct symbols in its two duads. By exchangeability and the marginal variance 94/45, distinct seams have covariance −94/225 and correlation −1/5. The covariance does not detect the excluded joint support.

## The joint lower bounds and the exact count

For a chosen group of names let U be the union of their removed duads, C the complementary core, c the number of components of the induced forest T[C], and f the number of T-edges internal to U. The elementary tree identity is
```
Σ_(v∈U)(degree_T(v)−1) = c−1+f.
```
Indeed outside degrees count a crossing edge once and an internal outside edge twice. The sum of seam defects counts this quantity **plus** degree−1 once more for each duad carrying two of the chosen names. This intersection term is real, not part of a disjoint sum.

For two names, C is the six duads on the other four symbols, and its ambient disjointness graph is three matching edges. Thus c≥3. The minimum two forces all three core edges, no outside–outside edge, and the common outside duad ij to be a leaf. Each of the eight singly marked outside duads has one available neighbor in each of the three core components, and ij has six possible neighbors in C. On collapsing the core matching, to connect the three nodes either one outside duad has degree three or two outside duads have degree two. For defect split (2,0), one degree-three vertex can be chosen in four ways and gives 4·6·3⁷ trees. Two degree-two vertices on the same side can be chosen in binom(4,2) ways; there are six ordered choices of distinct component edges, giving binom(4,2)·6·6·3⁶ trees. Their sum is 209,952. For split (1,1), choose one outside vertex from each side, giving 4²·6·6·3⁶=419,904. Symmetry gives the (0,2) coefficient. Dividing the sum by the known total 3⁹·5⁸ gives the probability.

For three names, C is three mutually intersecting duads and hence three isolated core vertices. A singly marked outside duad has only one possible core neighbor. If total defect were at most three, either f=0 with at most one excess degree on doubly marked duads, or f=1 with all doubly marked duads leaves. Neither can connect three core vertices: in the first case there is at most one bridge between core components, and in the second only the sole outside–outside edge can bridge them. Four is achieved, for instance, by making one doubly marked outside duad adjacent to all three core vertices and attaching every other outside duad as a leaf to its own available core neighbor.

## The literal p²qr chart and its limit

In the [older F=U+S divisor chart](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md), the proper divisors of p²qr are the ten edges of a marked K5. First delete name i to get that K5's ten labels. Then delete a chosen name j matching the marked hub: the common core labels are **p,q,r,pq,pr,qr**, and disjointness pairs them as (p,qr), (q,pr), (r,pq). The record of a prime in each matched pair can be sent by the archived tagged bijection to p²,p²q,p²r respectively. This ties the three repeated-prime tags to the three disconnected core components that have to be joined in the joint seam. The remaining hub edge pqr distinguishes the hub and is squarefree. In particular the divisor count F=U+S is not a literal partition until the copy of U is tagged, just as summing seam degrees without keeping their intersection would lose the extra contribution above. This is a marked graph dictionary; it claims no invariant correspondence with multiplication or the unlabeled surface.
