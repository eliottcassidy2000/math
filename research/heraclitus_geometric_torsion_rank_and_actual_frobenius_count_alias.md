# Torsion dimension is a product invariant, not a Frobenius comparison

## Original-source ledger

Reading map: [#1058](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/e1727b45687f7853c53954dfe77cbc34e6ac6000), checked against the [MIT verification index](https://math.mit.edu/~drew/alpoge-anon-claude/index.html) and the pinned original import. This is a declaration audit and independent finite-field argument, not a new Lean build.

- [P.M87862:29–69](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M87862.lean#L29-L69): `w522409` is an additive equivalence on product points, and `w710679` transfers the size of a multiplication kernel through it. In `w063600`, (T) is applied separately to (A,B,A\times B) at n=2 over the algebraic closure of the rationals, with each variety's own dimension. The product cardinality and injectivity of powers of two then prove dimension additivity. This is not a dimension count on rational 2-torsion over the base field.
- [P.M94952:10–11](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M94952.lean#L10-L11) `v490912` calls `w450371`. [P.M60010:150–253](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M60010.lean#L150-L253) uses the complex lattice quotient `w080844` for the division and size calculation. `v478784` specializes division solutions; `w199536` places every complex torsion point in the algebraically closed image using the finite-image argument. `w491231` moves the count along an embedding of algebraic closures over the number field. These are point and cardinality transfers, not a comparison isomorphism with finite-prime Frobenius.
- [P.M95388:111–148](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M95388.lean#L111-L148), `w934978`, uses the product package's dimension equality in its induction from the dimension-zero point and one elliptic factor. It also takes separate product function-field generation and good-reduction inputs. The size computation does not replace those.

## Exact observable from finite-field torsion point counts

For prime-to-characteristic `ell`, put `V=A[ell](Fbar_q)`, with Frobenius F and dimension (2g) over the field of ell elements. The count over (F_{q^k}) is `ell^dim ker(F^k-I)`. So the eventual maximum recovers (g). If a dimension ceiling (D) for (V) is known, one uniform extension suffices: take
```
K_D = ell^ceil(log_ell D) · lcm(ell^j - 1 : 1 ≤ j ≤ D),    D ≥ 1.
```
This is the least single universal exponent in the unrestricted GL_D model. Over a splitting field, all eigenvalues of degree j have order dividing ell^j−1, and in characteristic ell the nilpotent blocks are killed by the least ell-power at least D. Conversely, a single unipotent block of size D forces that ell-power, and multiplication by a primitive element of the field of size ell^j on a j-dimensional summand forces each ell^j−1. No claim of sharpness for the smaller class of realizable abelian Frobenius matrices.

More precisely write (k=m\ell^a), with (ell\nmid m). For each irreducible factor (f) of Frobenius, let (d_f) be its root order and (b_{f,s}) its number of primary blocks of size (s). If (d_f\mid m), then (X^k-1) is divisible by exactly (f^{\ell^a}); otherwise that block contributes zero. Therefore
```
dim ker(F^k-I) = sum_(f : d_f|m) deg(f) · sum_s b_(f,s) min(s,ell^a).
```
Möbius inversion in the prime-to-ell index recovers exactly the weighted aggregate for each eigenvalue order at each power ell^a. It does not distinguish irreducible factors of one order, nor necessarily Jordan sizes: in characteristic two, unipotent block lists (4,2) and (3,3) give the same sequence of kernel dimensions (2,4,6,6,...).

## The ambiguity occurs on actual elliptic curves at one prime

Over F_23, take (E:y^2=x^3+x+1) and (E':y^2=x^3+x+6). Both discriminants are nonzero. Directly looping over the 23² affine x,y pairs and adding the point at infinity gives 28 and 21 rational points, hence traces −4 and 3 respectively. Reduce the characteristic polynomials of 23-Frobenius modulo 11. They split with roots (3,4) and (9,5) in F_11. These four roots have order exactly 5. Thus for **every** extension degree k both curves have the same 11-torsion count: 121 if 5 divides k, and 1 otherwise. Yet their marked mod-11 Frobenius modules are not isomorphic: their traces are 7 and 3 modulo 11. The example concerns only counts of the marked 11-torsion, not all rational-point counts of the curves.

This separates the numerical rank read used by the product proof from a Frobenius comparison that would have to preserve maps. Even all extension counts at one fixed torsion level are insufficient. At the residue characteristic, geometric points can additionally miss nonreduced torsion, so the prime-to-characteristic rank read cannot be transferred there unchanged. Neither result identifies the unpublished absolute-shtuka object.
