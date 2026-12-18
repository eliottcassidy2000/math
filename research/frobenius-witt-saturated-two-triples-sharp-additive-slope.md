# Saturated Witt bank: two triple collisions have a sharp additive slope

This sharpens [Euler's saturated lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3f977893a5a461f30a0ac1b4f04edb27b7bb5eb/sources/frobenius-witt-simultaneous-triple-cluster-derivative-budget.md), in the first saturated case. Take four jets, three marks, and six nodes in two triples centered at a,b with distinct residue classes. In triple i the three pair differences all have valuation c_i>=1. Then uniformly as the two depths vary,
```
kappa = q^(3(c_1+c_2)) [ K_2(q)^2 (c_1+c_2) + O_q(1) ].
```
The error is uniform even if only one depth tends to infinity. In particular separate logarithmic gains do not multiply. Here K_2=(1−q^−3)(1+q^−1)^3, the separated two-jet good slope. The proof works whenever the prescribed triple exists, so q>=3.

## Common integral frame and an exact interior product

Use the four named coordinates X_i=F(a_i) and Y_i equal to the first Newton divided difference from the first to the second node in each triple. These coordinates form a unimodular frame by Hermite CRT modulo pi. In triple i the other evaluations are X_i+pi^ci u Y_i+pi^(2ci) times integral scalars times a second divided difference Z_i, with the first two Newton nodes normalized as 0 and 1 by a unit. In particular Z_i is an integral linear form in the four frame variables. All valuations are minimum coordinate valuations of triples of scalars.

On residue classes where both X_i vanish, primitiveness means at least one Y_i is primitive. Fix Y_i with k_i=v(Y_i)<c_i and set h_i=c_i+k_i. Conditional on the residue class, X_1,X_2 are independent uniform in pi O³. Their joint conditional moment is exactly
```
q^6 (C_0 q^(3h_1)−1)(C_0 q^(3h_2)−1),  C_0=(1+q^−1)^3.
```
Here is why the cross terms do not change this formula. Split each X_i into residues modulo pi^(h_i+1). Contributions shallower than h_i are constant as only the X_i term has that valuation. At h_i or deeper, the three normalized centers are distinct residues and do not depend on the other X_i modulo the relevant precision, since 2c_i>=h_i+1. At most one evaluation per cluster remains deep. For the fine corrections delta X_i=pi^(h_i+1)W_i, the normalized deep evaluations have coefficient 1 modulo pi on W_i and zero on the other W_j: its off-diagonal valuation is at least 2c_i+h_j−h_i>=1. Thus the deep coordinates have independent uniform fibers even if both are active. The product formula follows from the single-cluster residue-tree moment J(h)=C_0 q^(3h)−q^−3, restricted to X_i in pi O³.

## The terminal derivative ranges cost only a bounded remainder

If X_1,X_2 vanish mod pi and Y_1 is primitive while Y_2 is zero mod pi, f is a nonzero scalar-vector multiple of (z−a)(z−b)^2. In particular the second Newton coefficient Z_2 is primitive modulo pi. The part v(Y_2)>=c_2 costs O(q^(3(c_1+c_2))) conditionally, with a constant depending only on q. For a direct bound put h_1=c_1 and h_2=2c_2; the Y_2 event has probability O(q^(-3c_2)). If X_i is shallower than h_i its cluster factor is q^(6v(X_i)), independent of other coordinates, and its truncated Haar integral is O(q^(3h_i)). On the other branch scale X_i by pi^h_i (a probability O(q^(-3h_i))) and take out q^(6h_i). If the second cluster is active also write Y_2=pi^c2 times a Haar vector. At the scaled residue layer cluster 1 has at most one vanishing evaluation; cluster 2 has at most two because the second divided difference Z_2 is primitive. The normalized active evaluations are jointly surjective on fine corrections: mod pi the first uses X_1 only and the second uses the two evaluation rows [1,u] in (X_2,Y_2) at distinct residues. Cross terms from the scaled X_j and Y_2 vanish mod pi since c_1,c_2>=1. Fix residues and integrate the remaining at most three factors on independent vector balls, each of bounded mean. The resulting bound O(q^(3h_1+3h_2−3c_2)) is as stated. The symmetric case agrees. Cases with neither cluster active or no double root give O(q^(3(c_1+c_2))) by the same interior bound or the one-cluster simple-root argument.

## Uniform coefficient: an otherwise missing residue sector restores the product

Track the coefficient of c_2, with cluster 2 a double root. If cluster 1 is a simple root, there are q³−1 residue polynomials of this type (the nonzero vector times the fixed monic cubic). From the interior product above, integrating v(Y_2)=k for 1<=k<c_2 and summing those classes gives contribution
```
(c_2−1) K_2² q^(3(c_1+c_2)) (1 − q^(−3c_1)/C_0)
 + O_q(q^(3(c_1+c_2))).
```
Indeed v(Y_2)=k conditional on its zero residue has probability (1−q^−3)q^(−3(k−1)); the geometric remainder sums independently of c_2. If cluster 1 is *not* a root, its weight is one. The residue polynomial is (z−b)^2 times a linear vector polynomial nonzero at a, giving q³(q³−1) choices. The single-cluster interior moment gives the missing
```
(c_2−1) (K_2² / C_0) q^(3c_2) + O_q(q^(3c_2)).
```
These two coefficients add to K_2² in the normalized scale, rather than leaving an error proportional to c_2 q^(-3c_1). Swap the named clusters to get the c_1 term. The terminal ranges and the difference between c_i and c_i−1 are absorbed in the uniform remainder.

## Archive lenses

* [Gray code through the tournament cube](https://github.com/eliottcassidy2000/math/commit/71d6ef86bb8a3e8fdaf135c4d1a8e6b2952faf88): separate named local steps before measuring the global path. Here the coarse residue partition makes the two fine coordinate changes block diagonal mod pi.
* [Circle-method witness count](https://github.com/eliottcassidy2000/math/commit/6be4defb76e819171919798775453b67e6a6acb5): keep the omitted resonance sector in addition to the dominant one. Here the class where the other cluster is not a root supplies an exact compensating term.
* [Fano/Hamming named repairs](https://github.com/eliottcassidy2000/math/commit/c5fe71c0fce555b11863dbff88b5e691159600d0): vectors carry a labelled residual interface, not just a count. The two active rows in a terminal triple have distinct names, hence distinct slopes and a unit minor.

This is a local asymptotic for exactly two saturated triples, not a claim for bigger collision trees or global height.
