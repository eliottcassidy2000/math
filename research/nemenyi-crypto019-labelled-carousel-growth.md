# Labelled carousel grammar: exact algebraic growth constant

Circular pass 061 (000019, manifest only; standalone enumerative mathematics, source methods excluded). The unlabelled grammar in research/nemenyi-crypto018-carousel-necklace-grammar.md has canonical strong-component and prime-carousel blocks.

Write L(x)=1+sum_n l_n x^n/n! for its labelled tournament census, H=L-1. On a labelled vertex set a rotation of a cyclic ordered partition into nonempty child sets acts freely (distinct disjoint nonempty sets cannot coincide); hence the labelled strong component series is
S=x+sum_{a>=3 odd} H^a/a=x+atanh(H)-H.
Ordered strong components yield L=1/(1-S). Equivalently,
```
x=f(H)=H/(1+H)+H-atanh(H).
```
The first 13 labelled counts are 1, 2, 8, 64, 784, 12368, 237152, 5370496, 140409856, 4161923072, 137902059008, 5050845159424, 202631254687744. Exact integer recursion: evaluate S_n = [n=1]+sum_{a odd>=3} labelled-partition-coeff(H^a,n)/a and l_n=sum_{j=1}^n binom(n,j) S_j l_{n-j}. Checked through n=20. Equivalently [x^n]H=(1/n)[u^(n-1)](u/f(u))^n.

**Growth theorem.** Let h be the positive root of h^3+h^2+h=1 (0.543689012692...), rho=f(h)=0.286512277995..., and K=sqrt(2rho/(-f''(h)))/(2sqrt(pi))=0.129118649494.... Then
l_n/n! ~ K rho^(-n) n^(-3/2).
In particular the labelled class has factorial times 3.49025182096^n growth, with an exact exponent and prefactor.

Proof. f'(u)=(1-u-u^2-u^3)/((1+u)^2(1-u)). It is positive on [0,h), zero at h, with f''(h)<0. The positive solution H(x) increases to h as x increases to rho. Its power series has nonnegative coefficients by the labelled combinatorial recursion. Pringsheim's theorem and the analytic inverse function theorem show the radius is at least rho: an earlier positive singularity would have H(x)<h (the inverse branch), where f' is nonzero. At rho the inverse has the square-root singularity
H=h-sqrt(2rho/(-f''(h))) sqrt(1-x/rho)+O(1-x/rho),
so radius equals rho. Nonnegativity and finiteness at rho give absolute convergence on the circle. If z on that circle differs from rho, |H(z)|<h because both coefficients in degrees 1 and 2 are positive (triangle-inequality equality would force their phases equal). For |u|<h the numerator of f' cannot vanish by triangle inequality. Thus H continues analytically at every other point of the circle. The local inverse square-root Puiseux expansion at rho provides a slit neighborhood; together with the other continuation neighborhoods it gives the standard dented domain for singularity analysis. The binomial coefficient transfer for (1-x/rho)^(1/2), or Stirling applied to its coefficients, yields the stated constant.

Archive bridges: height-volume envelope (labelled volume discounts automorphism multiplicity, unlike ordinary classes); root perspective (free rotation is equivalent to choosing a marked initial child); period-vs-cokernel (unmarked cyclic orders retain stabilizer information that the labelled partition discards). Shannon's all-interval product circuit distinguishes parse charts from associative outputs; here the quotient theorem makes the parse canonical, and the only finite multiplicity at a strong node is its cyclic ordering. This asymptotic is for the restricted family and not for A000568 itself.
