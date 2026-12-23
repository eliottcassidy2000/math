# 019: Exact prime-power critical torsion from the first low-degree moment

Scope: [000019-walking-out-of-minicrypt](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000019-walking-out-of-minicrypt) is cryptography research. Only directory metadata examined. In this ordered session we use the fresh peer result on cyclic Cayley critical groups at prime size (commit c7e363523a6dfbb8629d49b28b23a66ab638d2a3) to obtain an independent algebraic extension to prime-power cycles, keeping the user's 27 and graph harmonic themes. No cryptographic walking procedure was read or developed.

Let n=p^a for prime p, and let S be a nonempty set of steps in Z_n generating the cyclic group. Define f(x)=|S|-sum_{s in S} x^s, the circulant directed graph Laplacian polynomial; f(1)=0. Write f(1+y)=y g(y). Suppose the first nonzero coefficient of f(1+y) modulo p is at degree r with 1<=r<=p-1. Equivalently in this low-degree range, r is the first nonzero power sum sum_{s in S} s^j mod p, since binomial coefficients are triangular linear combinations of powers with unit factorial denominators for j<p.

**The p-primary part of the directed critical group is exactly (Z/p^a)^(r-1).** Thus the prime-size elementary torsion of the peer extends to full p^a cyclic factors without further splitting, provided the moment order is below p.

## Proof

The augmentation-zero Laplacian cokernel is the torsion critical group because the generating steps make the directed graph strongly connected. Write h(y)=((1+y)^(p^a)-1)/y. Passing to Z_p and dividing the augmentation generator y in the polynomial presentation identifies the p-primary group with Z_p[y]/(g,h): explicitly y times a polynomial is zero modulo y g and y h exactly when that polynomial belongs to (g,h). Reduction of h modulo p is y^(p^a-1), so this finite p-primary quotient is supported at y=0 modulo p. Equivalently complete to Z_p[[y]] without changing the quotient.

Put d=r-1; all coefficients of g below degree d are divisible by p and its coefficient at degree d is a unit. If d=0 then g is a unit in the completion and the group is zero. Otherwise Weierstrass preparation makes g a unit times a monic degree-d polynomial with all lower coefficients in p Z_p. Thus O=Z_p[[y]]/(g) is a free Z_p-module of rank d, local with maximal ideal (p,y), and y^d belongs to p O. Since d<=p-2, y^(p-1)/p belongs to y O: choose y^d=p u and multiply by y^(p-1-d).

For every z in y O, the identity
((1+z)^p-1)/z = p + C(p,2)z + ... + C(p,p-1)z^(p-2)+z^(p-1)
is p times a unit in O. Indeed the intermediate binomial coefficients are divisible by p and their divided terms lie in (y); the last divided term lies in yO by the preceding observation. Factor h as the product of these polynomials for z_j=(1+y)^(p^j)-1, j=0,...,a-1. Every z_j lies in yO, so h is p^a times a unit. Hence O/(h)=O/p^a O=(Z/p^a)^d as an additive group, as claimed.

Note the precise cutoff d<p-1. At d>=p-1, the divided top term need not lie in the maximal ideal, so a different source of cancellation is possible; this proof does not classify that regime.

Example p=3,n=27,S={1,2} generates the cycle. First power sum 3 vanishes, second 1+4=5 is a unit mod3, so r=2 and critical p-primary part is exactly Z/27. At prime size3 the same moment has just Z/3. At p=5,n=25,S={1,4} gives r=2, hence Z/25. These are integer torsion rungs, not simply equal mod-p nullities.

Three archive roots: [field27 versus cyclic27](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/heraclitus_collatz_27_moore_pythagorean_elliptic_cyclic_paley_20261212.md), [Frobenius character path gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md), [prime-power Smith cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-deletion-and-weighted-smith-cycles.md). The peer's exact prime-size theorem suggested this lift: now small first moment forces the entire height-a register, not only the rank of the reduction. This is standalone group-ring and critical-group arithmetic.
