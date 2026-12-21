# Uniform finite wire premium for semisimple elliptic addition

This addresses the missing uniform additive gap in [Riemann's exact wire equality obstruction](riemann-elliptic-wire-cut-equality-obstruction.md), for coefficient characteristic prime to the point-group order. The geometric rank introduced by [Kopparty, Moshkovitz and Zuiddam](https://arxiv.org/abs/2002.09472) gives a one-line structural improvement on the three flattenings, with a rectangular optimization that is independent of orientation of the three wires.

Let D be the number of labels of the finite abelian group (or its k-th tensor-power order), and suppose the base field has characteristic not dividing D. Over its algebraic closure Fourier changes of basis make the addition tensor the diagonal D-label tensor, with geometric rank D. The three-wire tensor with edge dimensions a,b,c is rectangular matrix multiplication. If it restricts to the addition tensor by local linear maps, geometric-rank monotonicity implies
```
D <= GR(MM_{a,b,c}) <= (3/4)(abc)^(2/3)+1/4.
```
Thus at unit edge lengths the finite exact wire price is at least
```
log2(abc) >= (3/2) log2 D + (3/2) log2((4-1/D)/3).
```
The additive premium approaches 0.622556 bits as D grows. It is uniformly strictly positive for D>1; for D=9^k it is at least (3/2)log2(35/27), about 0.562 bits. This is consistent with the sharp regularized leading price, since division by k removes the additive term. It does not assert that this constant is sharp for tensor restriction.

## Proof of the rectangular inequality

Geometric rank is the codimension of the bilinear zero locus, invariant under the order of three factors and monotone under restriction (the cited paper); for the diagonal tensor the equations are independent coordinate products, so the zero locus has codimension D. Order the wire dimensions a<=b<=c using permutation symmetry of matrix multiplication. Stratify pairs X (a by b), Y (b by c) with XY=0 by rank r of X. The stratum has dimension r(a+b-r)+(b-r)c; its codimension is ab-r(a+b-c)+r^2. The minimum is at r nearest (a+b-c)/2 if positive and at zero otherwise. Because c>=b, the nearest minimizer is eligible. Hence
```
GR <= ab-(a+b-c)_+^2/4+1/4.
```
Set b=ka,c=la, l>=k>=1. The continuous part divided by (abc)^(2/3) is
```
f(k,l)=[k-(1+k-l)_+^2/4]/(kl)^(2/3).
```
For l>=k+1 f decreases in l. For k<=l<=k+1 set s=1+k-l in [0,1]. The sign of the derivative in l is the sign of 3ls-4k+s^2=-(2s^2-3(1+k)s+4k). The quadratic in parentheses decreases on [0,1] and at s=1 equals k-1>=0. So f maximizes at l=k. Then f(k,k)=(k-1/4)/k^(4/3), decreasing for k>=1 by derivative (1-k)/(3k^(7/3)); maximum 3/4 at k=1. The rounding error at most 1/4 completes the proof.

## Scope

The tensor price here is unit-length three-wire cost with linear restrictions from one rectangular matrix multiplication tensor. For semisimple abelian point groups, this works over Q, R, C and finite fields of characteristic prime to D. In the modular (characteristic divides D) case the addition tensor need not have geometric rank D: e.g. the nine-label rank-two group in characteristic 3 has a radical slice of rank at most 6 on a codimension-one locus. We do not claim the same positive premium there. This is an exact finite-precision distinction separate from the earlier ordinary rank p² vs 2p²−p−2 and separate from the cyclic-versus-split tower. It illustrates the survey's layered pigeonhole argument without claiming a proof of Tate or BSD.
