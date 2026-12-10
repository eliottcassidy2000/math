# Cyclic quartic elliptic quotients of a nonzero Pollock norm–product fiber

Fix N and P over a field k of characteristic not 2, with
`P(N³−27P²)≠0`. Let C be the smooth projective model of
`a²+b²+c²=N, abc=P`, the nonzero-product fiber of the
Hadamard coordinates of a centered quartet. Write
```
E: Y²+NXY+P²Y=X³,
F: Z²=X(N−X)²−4P².
```
In the elliptic splitting `Jac(C) ∼ E × F³`, all four maps
from C have degree four, but the three maps to F are **cyclic
quartic**, whereas the map to E is a Klein-four quotient.
Each cyclic map has exactly two geometric branch points, both
totally ramified. The resulting sum-of-pullbacks isogeny has
**degree 256**, and its kernel is killed by four. These facts
refine the unpolarized splitting.

## 1. Four maps and two distinct types of quotient

The homogeneous equations are a quadric and a cubic in P³.
At infinity exactly one of a,b,c vanishes, and the gradients
are independent. On the affine part all three are nonzero,
and failure of independence forces `a²=b²=c²`, hence
`N³=27P²`. The smooth complete intersection is geometrically
connected and has genus four by adjunction.

The standard E map is `X=−b²c², Y=b⁴c²`. It is the quotient by
the even sign-change group V, since the formulas recover
the three squares when X and Y are nonzero. For the F map
marked by a, use
```
f_a: (a,b,c) ↦ (a², a(b²−c²)).
```
The identity defining F follows from
`b²+c²=N−a²` and `a²b²c²=P²`. A generic point on F gives
two choices of a, then the individually labeled squares b²,c²,
then two choices of b, with c fixed by the product. Its map has
degree four. The automorphism
```
τ_a(a,b,c)=(−a,c,−b)
```
preserves this map and is of order four, with square the
even sign change of b,c. Thus this is a C₄ quotient over k, not
just a composition of two unspecified double covers. In the
signed permutation group on three coordinates, equivalently
the S₄ acting on the four Hadamard roots of the quartet,
τ_a is a four-cycle. The other two maps are obtained cyclically.

Neither τ_a nor its square has a fixed point on the affine
fiber because P is nonzero and the characteristic is odd.
At infinity the only fixed points of the square are the
two with a=0; both are fixed by τ_a as well, since there
`[b:c]=[1:±i]` with `i²=−1`. Thus there are exactly two
totally ramified points, mapping to two different branch
points (they are singleton orbits). They are individually
k-rational exactly when −1 is a square in k.

## 2. The natural polarized isogeny has degree 256

Let A be E×F³, each factor with its usual principal polarization.
Let `φ:A→Jac(C)` sum the four pullbacks, with dual
`ψ:Jac(C)→A` given by the four pushforwards. The standard
pullback/norm identities are also the mechanism behind
[Jacobian decomposition via idempotents](https://arxiv.org/abs/1702.00484).
Here there is a direct computation.

On the E map the sign group V acts trivially. On the F map
marked by a an even sign change acts on the target by elliptic
negation exactly when it changes the sign of a, because the
second coordinate is `a(b²−c²)`. The three F maps therefore
carry the three distinct nontrivial characters of V. It follows
that each off-diagonal pushforward–pullback is zero: select
a sign element on which the source and target characters
differ. Inserting it in the composition equates the map to
its own negative, and homomorphism groups of abelian varieties
are torsion-free. Each diagonal entry is multiplication by
four by the degree-of-cover formula. Hence
```
ψφ=[4]_A .
```
This proves the isogeny (both dimensions are four), identifies
the pullback of the Jacobian polarization as four times the
product polarization, and gives `deg φ=√(4^8)=256` by duality.
Its kernel sits inside A[4]; equivalently it is the maximal
isotropic subgroup specified by this polarized gluing.
This does not assert that its invariant factors are all order
four or all order two.

## 3. A two-elliptic finite-field point sieve

For any finite field F_q of odd characteristic with
`P(N³−27P²)≠0` in that field, the maps above are defined
there; the same isogeny gives
```
#C(F_q) = #E(F_q)+3 #F(F_q)−3(q+1).
```
The number of ordered affine triples is this quantity minus
`3(1+χ_q(−1))`, the three possible vanishing coordinates
at infinity, each with two or no rational points.
Thus the marked norm–product fiber can be counted locally
with two one-variable elliptic character sums, without
enumerating triples or resolving a genus-four Jacobian.

For the integer collision (1,10,12) versus (2,4,15) we have
N=245, P=120. Direct enumeration gives:
```
p     #E    #F    #C     affine
7       9    13    24      24
13     12    20    30      24
17     18    26    42      36
19     18    26    36      36
29     27    39    54      48
41     51    43    54      48
```
For E, sum the number of roots of the Y-equation for each X
and add infinity; likewise for F. For C, count nonzero affine
triples and add the stated infinity points. The prime 7
already shows E and F are not Q-isogenous in this example.
This gives local counts, not a uniform bound for the global
nonzero-product collision sector.

## 4. A shared 2-division field, despite non-isogeny

The two elliptic factors are canonically 2-congruent in this
presentation. Let t run over the three roots of
`2t³−Nt²+P²=0`. They give the three nonzero 2-torsion points
`(X,Y)=(-t²,t³)` on E, since the condition for elliptic negation
to fix the point is `2Y+NX+P²=0`. Conversely one recovers
t as `−Y/X`: at a 2-torsion point the equation gives
`−Y²=X³`, and X is nonzero. On F the same t give the
three nonzero 2-torsion points `(X,Z)=(N−2t,0)`, because
`(N−2t)(2t)²=4P²`. The roots are distinct under the
nondegeneracy hypothesis. This bijection, taking origin to
origin, is an isomorphism of Galois 2-torsion modules: on
an elliptic 2-torsion group any permutation of the three
nonzero elements is additive. Consequently the E and F
2-division fields coincide, even in the explicitly
non-isogenous example above. The common cubic is exactly the
locus where two of the three coordinate squares coincide.
