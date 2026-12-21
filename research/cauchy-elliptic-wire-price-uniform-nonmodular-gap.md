# A uniform finite wire surcharge away from the group characteristic

[Riemann's determinant obstruction](https://github.com/eliottcassidy2000/math/blob/bdf0d3450f86e7b3c278e08d18fd835b70283479/research/riemann-elliptic-wire-cut-equality-obstruction.md) gives strict inequality in every characteristic. In characteristic prime to the order, the geometric rank of [Kopparty–Moshkovitz–Zuiddam](https://arxiv.org/abs/2002.09472) yields a uniform additive surcharge in [Feng's triangle-wire model](https://arxiv.org/pdf/2612.21913v1), valid even for arbitrary unbalanced wire dimensions.

Let the total dimension product of the three wires be W. Let D be the order of the abelian target label group (thus D=9^k on k copies of either nine-point curve's point group). If the characteristic does not divide D, then
```
W ≥ [ (4/3)(D−1/4) ]^(3/2).
```
The cost above the three-cut lower bound (3/2) log₂ D is therefore at least (3/2) log₂[(4/3)(1−1/(4D))]. For D=9^k this gives at least (3/2)log₂(35/27) > 0.56 bits for every k≥1 and tends to (3/2)log₂(4/3) > 0.62 bits as a lower bound. This is an additive total cost, not a positive gap per copy.

**Proof.** Pass to the algebraic closure; exact local restriction over the starting field remains a restriction there. The abelian multiplication tensor is diagonal by character evaluation and has geometric rank D. Its zero-contraction variety is defined by the D disjoint equations x_i y_i=0, so it has codimension D. Geometric rank cannot increase upon restriction (KMZ). Order the three integer wire dimensions a≤b≤c; the source tensor is rectangular matrix multiplication. Its geometric rank equals the minimum, over r=0,…,a, of (a−r)(b−r)+rc. Indeed, for a first matrix X of rank r in Mat_(a×b), its rank stratum has codimension (a−r)(b−r), and XY=0 imposes rc independent linear constraints on Y in Mat_(b×c). If c≥a+b, the minimum is ab. Otherwise the real minimizer r=(a+b−c)/2 is in [0,a], and the integer minimum is ab−floor((a+b−c)^2/4). The rounding loss in this latter minimum, compared to the real minimum, is at most 1/4 (the parameters are integers).

Write x=√(ab)=√(W/c). If c≥2x then geometric rank is at most ab=W/c≤2^(-2/3)W^(2/3), already less than (3/4)W^(2/3). If c<2x then c<a+b by AM–GM. Using (a+b−c)≥(2x−c)>0, geometric rank is at most xc−c²/4+1/4=√(Wc)−c²/4+1/4. The function √(Wc)−c²/4 on c≥W^(1/3) is nonincreasing, with maximum (3/4)W^(2/3) at the balanced point. Thus D≤(3/4)W^(2/3)+1/4, giving the claim. In particular unbalancing the wires cannot evade this geometric obstruction.

**Boundary.** This does not apply to the characteristic-three group algebras of the two nine-point curves, where character diagonalization fails. This is a genuine difference from the determinant argument. For example the split algebra F3[u,v]/(u³,v³) already has geometric rank at most seven: its nonzero-linear-term radical stratum has dimension eight and multiplication rank six, with a three-dimensional kernel. The zero-product variety therefore has a stratum of dimension eleven in dimension eighteen. No uniform modular additive bound is claimed. Nor is the nonmodular constant proved sharp.

## Follow-up: a stronger uniform gap in characteristic three

A different invariant does handle the modular case, with no change to the local-linear model. In fact, for the multiplication tensor of any D-dimensional algebra with a codimension-one affine family of units, let a,b,c be feasible wire dimensions. Then
```
ab−D+1 ≥ binom(ceil(D/c)+1,2)
```
and cyclic variants hold if the tensor has cyclically symmetric contractions. For an abelian 3-group algebra in characteristic three the family is augmentation=1: the augmentation ideal is nilpotent, as is seen by writing the algebra as a truncated polynomial ring in the cyclic generators minus one. Every element of that affine family acts invertibly. For the closure tensor the multiplication slices are followed by the invertible coefficient pairing, so each such slice has rank D.

Here is why this forces the inequality. The local map on the first leg is onto by full local rank, so its dual embeds the target slice space into Mat_(a×b). The affine unit family maps to a (D−1)-dimensional affine matrix space. A matrix X in it supplies a source slice of rank c·rank X, and applying the other two local maps cannot raise that rank. Thus rank X≥ceil(D/c) throughout the affine family. The [affine lower-rank bound of de Seguins Pazzis](https://arxiv.org/abs/1102.4027) says such a space has codimension at least binom(ceil(D/c)+1,2). This is more informative than recording the least rank or maximum singular rank. We use it in characteristic three, where the field has at least three elements.

For either nine-point group at tensor power k≥1, put D=9^k, W=abc and take c to be the largest wire. From the inequality and the three ordinary cut ranks,
```
W ≥ (D−1)c + D²/(2c) + D/2,     c ≥ W^(1/3) ≥ √D.
```
The right side is increasing for c≥√D. Substituting c=W^(1/3) and writing w=W^(1/3)/√D thus gives w⁴≥(1−1/D)w²+1/2+w/(2√D). If w≥√D/2 then w≥1.5, already larger than the threshold below. Otherwise the final term cancels the negative w²/D, yielding w⁴≥w²+1/2. In either case w²≥(1+√3)/2, so the total wire cost is at least **0.674976… bits** above the three-cut bound uniformly at every positive tensor power in characteristic three. This constant is a lower bound, not an optimum or a positive per-copy gap. It does not use diagonalization and applies to both point groups even though their radical layers and ordinary towers differ.
