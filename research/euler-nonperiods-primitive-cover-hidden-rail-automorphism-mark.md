# Non-periods, joint primitive marks, and the integral automorphism rail

[Dave Goel's Non-periods, §3](https://hexagonmath.org/pdf/2612.01765v1) uses a connected-fiber descent. The modular target has simply connected derived group and a one-dimensional torus quotient. A cocharacter that reads weight one on that quotient rules out a nontrivial central cover of the quotient. Lemma 3.3 then uses geometric integrality of the generic fiber to descend an algebraic rational function. The claimed arithmetic conclusions rely on the cited period–monodromy orbit theorem and the realization input; this note establishes a separate lattice theorem. The linked manuscript is not a proof of full Schanuel, and its discussion of relative Schanuel refers to Long–Le Blanc.

## Joint-mark obstruction of arbitrary order

For d >= 2 and m >= 2, consider the isogeny of split tori
```
(x_1,...,x_d) -> (x_1,...,x_(d-1), x_1 ... x_(d-1) x_d^m).
```
On cocharacters it is the integral matrix with first d−1 rows the coordinate vectors and last row (1,...,1,m). Its image L is the kernel of the residue map rho(y)=y_d−sum_{i<d}y_i mod m. Delete any one target coordinate and the projected lattice is all Z^(d−1): if the last coordinate is dropped, use the first d−1 standard inputs. If another coordinate is dropped, set that unobserved coordinate to satisfy the congruence. Thus even every proper subregister sees exact unimodular lifting, while the joint cover has kernel mu_m. In characteristic zero this kernel is not connected. Its Smith factors are (1,...,1,m). Checking separate primitive sections cannot replace checking one joint cocharacter section. The torus function field directly witnesses the degree-m obstruction: x_d is an m-th root of y_d/(product_{i<d}y_i), and that rational function has valuation one along y_d=0 in a coordinate compactification.

## The identical lattice mark cuts the ordinary automorphism group

Let A=Z^d and D=A⋊<s>, with s acting by −1. Translations A are characteristic: precisely the translations other than 0 have infinite order, whereas every element in A s has order two. Each automorphism is therefore uniquely (a,g), with g in GL_d(Z) acting on A and s sent to a s. Keeping the actual subgroup D_L=L⋊<s>, and not just its isomorphism type, cuts out exactly
```
L ⋊ { g in GL_d(Z) : rho g = u rho for some unit u mod m }.
```
Indeed preservation requires gL=L and a in L. The former is exactly that g induce an invertible endomorphism of the cyclic quotient A/L. The mark is genuine: abstractly D_L ≅ D and forgetting which inclusion was used loses this stabilizer.

The index is m times the number of primitive length-d rows modulo m up to multiplication by a unit, namely
```
m * product_{p^e || m} [ p^((e−1)(d−1)) * (p^d−1)/(p−1) ].
```
The row action is transitive: over each Z/p^e a primitive row can be completed to determinant-one, combine by CRT, and lift SL_d from Z/m by elementary matrices. Units act freely on primitive rows. Count all rows except rows divisible by p, and divide by phi(p^e). This is an exact price for retaining the marked rail, not a claim about finite-group halting or a period theorem.

## Archive routes

* The signed mod-21 wall distinguishes local signs from a shared CRT sign. Here every proper coordinate set lifts but the marked full residue can still fail.
* The Fibonacci matrix at 5 stays integral when independent scalar eigendirections do not. Here the full lattice remembers a Smith mark lost by every proper projection.
* The fivefold binary reverse maps preserve a marked section by odd averaging, while midpoint symmetry obstructs the even factor. Here the primitive section test detects the precise integral index instead of relying on a rational splitting.
