# Sharp single triple-cluster law for the critical three-mark Witt bank

This sharpens [Euler's logarithmic lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c2e9abb49ca75cea2066d18c69d8c0a0120a3ede/sources/frobenius-witt-triple-cluster-logarithmic-height-factor.md), including an exact leading coefficient. Work in the critical split three-mark model with even d>=4, g=3d/2, one plane per node. Suppose the only collision is one triple at 0, pi^c, u pi^c, with u and u−1 units. The other g−3 nodes have pairwise distinct nonzero residue classes. Define K_j(q) to be [the good-prime slope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9eda9f20a45a95d50d244b5e30fb4d9151822836/sources/frobenius-witt-projective-normalized-euler-product.md) for j jets and 3j/2 separated nodes. Then, uniformly over all these unit positions as c grows,
```
kappa_c = q^(3c) [c K_2(q) K_(d−2)(q) + O_(q,d)(1)].
```
Consequently the local residual factor is asymptotic to (K_2 K_(d−2)/K_d) c q^(−3c(beta−1)). The factor from the triple is not bounded by a pure inverse Vandermonde estimate. At d=4 the coefficient is K_2².

## 1. Named cluster register

Let F be an integral degree <d vector polynomial of three coordinates, and partition its primitive shell according to its full residue polynomial f. Let I be the isolated nodes on which f vanishes, s=|I|. They are the only isolated nodes whose weights can differ from one. With three-coordinate Newton divided differences X,Y,Z at the cluster, its evaluations are
```
F(0)=X,    F(pi^c)=X+pi^c Y,
F(u pi^c)=X+u pi^c Y+u(u−1)pi^(2c) Z.
```
Modulo pi, X,Y,Z are the constant, linear and quadratic coefficients. Any combination of the first b of these registers with evaluations on I is a split surjection if b+s<=d: modulo pi this is polynomial CRT at the b-fold root at 0 and s distinct other roots. Complete the rows to an integral basis. Conditional on f, the named coordinates are independent uniform on their prescribed residue balls, including a chosen complement.

If the cluster is not a root of f, its weight is one; this sector is O_(q,d)(1). If it is a simple root of f, Y is primitive and s<=d−2. Use the frame with X,Y and I, and fix all its coordinates except X. Then Z is affine in X with integral scalar coefficient, so each of the three evaluation functions in X has scalar coefficient 1 modulo pi. After dividing by those units, their centers are congruent at depth c and separate after one more digit. Integrating the cluster factor in X costs O_q(q^(3c)); weights at I have bounded expectations.

## 2. Double root and the c equal contributions

If both the constant and linear coefficients of f vanish, then s<=d−3 (f is nonzero). Thus the frame with X,Y,Z and I is available. Conditional on f, X and Y are independent uniform in pi O^3, and all isolated active weights have mean M=q²+q+1 independently. The integral of a single inverse-square weight over uniform O^3 is G=1+q^−1+q^−2, hence M=q²G.

For k=v(Y) between 1 and c−1, the centers of the three X evaluations have all pairwise depths exactly h=c+k, regardless of Z. For uniform unrestricted X, their joint moment is
```
J(h)=q^(3h) C_0 − q^−3,   C_0=(1+q^−1)^3.
```
At h=0, the three contributing residue balls are disjoint, giving J(0)=3G−2. Each common digit gives J(h)=(1−q^−3)+q^3 J(h−1), which proves the formula. Restricting X to pi O^3 changes J to q³[J−(1−q^−3)]=q³(q^(3h)C_0−1). Multiply this by the conditional probability (1−q^−3)q^(−3(k−1)) of depth k. Each k contributes
```
q^6 (1−q^−3) C_0 q^(3c) + O_q(q^(−3k)),
```
with the same leading coefficient. Here (1−q^−3)C_0=K_2(q).

For k>=c the total is only O_q(q^(3c)): drop the three fixed-residue constraints on X,Y,Z at cost at most q^9. Outside X∈pi^(2c) all three valuations equal v(X), giving a geometric sum O(q^(6c)) before imposing v(Y)>=c, which costs q^(−3c). Inside X∈pi^(2c), divide X by pi^(2c) and Y by pi^c. The three scaled evaluations are then independent uniform by the triangular Newton matrix with unit diagonal after unit rescaling. Their mean is G³, and the depth gain q^(12c) times the probabilities q^(−6c)q^(−3c) again yields q^(3c). Thus the double-root sector for this particular residue f contributes
```
M^s q^(3c) [c q^6 K_2(q) + O_q(1)].
```

## 3. Sum over nonzero residue polynomials

The residue classes each have mass q^(−3d). Expand M^s as the sum over selected nodes in I with weight (M−1) per selected node. The probability of a specified j-subset of isolated roots, the prescribed double root at 0, and f nonzero is q^(−3(j+2))−q^(−3d) for j<=d−3, and zero otherwise. Thus
```
q^6 E[1_{X=Y=0 mod pi, f != 0} M^s]
 = sum_(j=0)^(d−3) binom(g−3,j) ((M−1)/q³)^j (1−q^(−3(d−2−j)))
 = K_(d−2)(q).
```
Combine with the earlier factor K_2. This identifies the coefficient as the product of two good-prime slopes even though the two marked blocks do not split at finite depth.

Archive lenses: [near-transitive flip interval](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301) motivates charging every legally retained intermediate slot rather than just one endpoint; [toothpick fertility automaton](https://github.com/eliottcassidy2000/math/commit/df9ec446d9de49042dba459a6dadc1a766da066d) motivates tracking exactly the repeatable double-root transition; [Clebsch/Bruhat residual carrier](https://github.com/eliottcassidy2000/math/commit/1e7cc6d8d8a98604ee884355b10f0f2a54eb6861) motivates keeping joint named incidences instead of identifying cells only by a scalar count. Here the joint incidence comes from Hermite interpolation. The result is for one residue-isolated triple with exactly its three pair valuations c, not arbitrary cluster trees or global heights.
