# The two depth-two axes have hidden nilpotence index four at every prime

For G=C_(p²)×C_(p²), let
```
A=F_p[X,Y]/(X^(p²),Y^(p²)),  X=x−1, Y=y−1.
```
Let J be the kernel of all normalized cyclotomic branch reads modulo p. The top branches have values in F_p[u]/u^E, with E=p(p−1), sending X,Y to (1+u)^a−1,(1+u)^b−1 for primitive pairs (a,b) mod p². Lower branches can also be checked via the substitution u↦u^p into this ring (and the trivial branch via u=0). Extending [the depth-one transverse result](https://github.com/eliottcassidy2000/math/commit/1dc7bbbbb2d14581d6051c1651cf3179f1bfa0a8) and [the triple-product construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797055646190639), the exact answer is
```
J³ ≠ 0,    J⁴ = 0
```
for every prime, not only p=3.

## Thick projective directions force the first possible degree

Work with a power-series representative f of a nonzero hidden element and let H_D be its lowest homogeneous form of degree D. For a direction Y=cX over F_p, read all branches with a=1, b=c+pd. Write y_c(X)=(1+X)^c−1 and expand
```
f(X,y_c(X)+V)=∑_j f_(c,j)(X) V^j.
```
In those branches V=(1+X)^c((1+X^p)^d−1)=X^p w_d(X) with w_d≡d mod X. For j≥p−1 the terms vanish modulo X^E automatically. For j=0,...,p−2, the coefficients X^(pj) f_(c,j)(X) form an unknown vector whose evaluations against powers of w_d vanish modulo X^E. Choose any p−1 distinct d: the Vandermonde determinant is a unit because its reduction is the usual Vandermonde on distinct field elements. Thus
```
v_X(f_(c,j)) ≥ E−pj       (0 ≤ j ≤ p−2).
```
The degree-D term in the substituted coordinates is H_D(X,cX+V). Its X^(D−j)V^j coefficient must vanish when D+(p−1)j<E. Hence every direction line divides H_D with multiplicity at least max(0,ceil((E−D)/(p−1))); the vertical direction follows by swapping X,Y. If that ceiling exceeds p−1, the omitted j≥p−1 are already beyond degree D and cannot introduce new terms.

The p+1 direction lines have product, up to a scalar, Δ=X^pY−XY^p. Therefore in the nontrivial range D<E we have D≥(p+1)ceil((E−D)/(p−1)), implying D≥(p²−1)/2. For odd p this bound is integral, and equality forces H_D to be a scalar multiple of Δ^((p−1)/2).

## Products

For p odd, the maximum possible total degree in A is 2(p²−1). A product of four hidden elements can survive only through degree-exact leading terms of the minimum degree just calculated. Their product is proportional to Δ^(2p−2), which is zero because Δ^p=0 in A. So J⁴=0.

For completeness the triple-product lower witness uses the truncated logarithm L(t)=∑_(1≤j<p)(−1)^(j+1)t^j/j. Let F=L(X)^p L(Y)−L(X)L(Y)^p. Under any branch, L((1+u)^c−1)≡cL(u) mod u^p; the leading Frobenius terms cancel and F vanishes to order at least 2p. Thus g=F^((p−1)/2) as well as X^E belong to J. In g²X^E the lowest homogeneous contribution has the nonzero monomial X^(p²−1)Y^E: the other monomials there exceed the X truncation. So J³ is nonzero. This also attains the minimum degree D above.

For p=2, E=2. The coordinate branches detect every nonzero linear term and degree at least two always vanishes; hence J=(X,Y)^2 in F_2[X,Y]/(X^4,Y^4). The triple X²·XY·Y² survives and every fourth product exceeds degree six.

Direct truncated branch evaluation checked the logarithmic witness on all p(p+1) primitive projective branch classes for p=3,5,7,11 (230 checks), finding minimum branch order 2p (modulo the relevant truncation). The argument is entirely finite special-fiber algebra, not an assertion about a global shtuka or arbitrary greater depths.
