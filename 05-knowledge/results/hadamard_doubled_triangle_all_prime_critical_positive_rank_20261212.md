# Beyond the tree count: critical groups for voltage planes of positive quadratic rank

Combine the [ramified coefficient test](https://github.com/eliottcassidy2000/math/blob/fdeee87001fd769c54dbbef81c384ba9462d188e/05-knowledge/results/hadamard_doubled_triangle_four_level_voltage_20261212.md) with [Shannon's quinary trace mechanism](https://github.com/eliottcassidy2000/math/commit/209d42aeb383a9e273e5c3f924cd6a4003652ef1). For a connected regular elementary-abelian p-cover of the doubled triangle, p>=5, the p-primary critical group is killed by p^r, where r is the deck rank. For r=2 this gives the exact p-primary group whenever the restricted leading quadratic has rank 1 or 2, at every such prime. This includes the deeper readings at 7 and 439.

## Exponent bound

In R=Z_p[F_p^r], eliminate an invertible two-by-two block of the graph Laplacian (its determinant has augmentation 12), leaving a scalar associated to the determinant D. The finite part of R/(D) is I/(D), for I the augmentation ideal. For v in I choose the rational inverse x of p^r v with trivial Fourier component zero. Its coefficients are sums of cyclotomic traces of v_chi chi(-g)/D_chi, one trace per projective direction. Each numerator has uniformizer order at least 1. The local determinant has order at most p-1: at p=5 the max is 4; at 7 it is 6; at larger primes it is at most 8. Consequently every trace argument has order at least -(p-2). This is the inverse different of Q_p(zeta_p) (the derivative of the cyclotomic polynomial has order p-2), so all the traces are integral. This gives p^r v=Dx in R, as required.

## Exact groups when r=2 and the quadratic rank is positive

Reduce the scalar presentation modulo p. The ring is k[X,Y]/(X^p,Y^p) and its augmentation variables may be any regular formal coordinates. The ideal (X^p,Y^p) is preserved by formal automorphisms in characteristic p, by the freshman's dream with the inverse substitution. The dimension of the determinant quotient, minus one, is the minimal number b of generators of the finite p-group.

* Rank 2: over an extension the quadratic is XY. Remove terms degree by degree: a monomial of degree >=3 is obtained by replacing one of X,Y in XY by a higher-order correction. The formal normal form is XY, and the quotient basis is 1,X,...,X^(p-1),Y,...,Y^(p-1). Therefore b=2p-2.
* Rank 1: split off the nonzero square lambda X^2. Every higher term divisible by X can be removed by a correction to X at one lower degree, since 2lambda is invertible. The formal normal form is lambda X^2+g(Y), with ord(g)>=3 (or g=0). Modulo Y^p, the monic quadratic makes the quotient free of rank two. X^p vanishes automatically because X^p=X(X^2)^((p-1)/2) and 3(p-1)/2>=p. Therefore b=2p-1. This works even when the pure radical term vanishes through the eighth read.

With e the valuation of the tree count given by the directional test, the group has e-b factors Z/p^2 and 2b-e factors Z/p. The rank-zero (totally isotropic) planes can occur at split primes and require computing the leading quartic or higher binary quotient; no rank-zero formula is asserted here.

On the rank-two example planes in the preceding note, the results are
* p=7: (Z/7)^4 + (Z/49)^8;
* p=439: (Z/439)^866 + (Z/439^2)^10.

The two examples are rank two because their projective quadratic has two distinct roots, seen from the exact list of directional packet orders. The distinction matters: the deep gate prices a relation by additional p-adic digits, without adding mod-p generators in the nondegenerate chart.
