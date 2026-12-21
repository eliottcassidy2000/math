# Exact prime onsets in the directed ternary torus and its diagonal quotient

The [Paley(27) minority cube](./cauchy-paley27-minority-cube-critical-group.md) is the directed Cartesian product C₃³; its nine-address base is the quotient by the diagonal translations. Let T_n=C₃^n with the n positive coordinate steps, and let B_n be its diagonal quotient (retaining arc multiplicities if step images coincide). For every prime p≠3, the full p-primary critical groups of both are determined by the following two-by-two rule, with exact first dimensions below.

For a Fourier character let a,b count the coordinates with values ζ,ζ², respectively, where ζ³=1, ζ≠1. Pair each nontrivial character with its inverse. Define Q(a,b)=a²+ab+b² and m=v_p(gcd(a,b)). Each pair contributes two cyclic factors with exponents
```
m,  v_p(Q(a,b))−m
```
(omit zero exponents). Use every pair for T_n and only a≡b mod 3 for B_n. For a≠b the pair multiplicity per unordered (a,b) is n!/(a!b!(n−a−b)!), and for a=b>0 it is half that number. The constant character contributes no finite factor.

## Exact onsets

| prime p | first n for T_n | number of C_p factors there | first n for B_n | number of C_p factors there |
|---|---:|---:|---:|---:|
| p≡2 mod 3 | p | 2 | 2p | binom(2p,p) |
| p≡1 mod 3, p=u²+uv+v² with u>v>0 | u+v | binom(u+v,v) | 2u+v | binom(2u+v,u−v) |

For example, 7 first appears in the cube in dimension 3, with three factors, but on the diagonal quotient it first appears in dimension 5, with **five** factors. Prime 2 first appears in dimension 2 on the torus and dimension 4 on the diagonal quotient.

## Integral Fourier calculation and minimality

The Laplacian on a character is multiplication by a(1−ζ)+b(1−ζ²). The graph is Eulerian, so its rooted reduced cokernel is the torsion part of its full Laplacian cokernel (replace the root row and column by the corresponding sums using integral basis changes). Since p≠3, Fourier transformation is integral after adjoining the unramified cube roots to Z_p: the inverse divides by a power of 3. Descending groups the inverse-character pairs as rank-two copies of Z_p[ζ]=Z_p[X]/(X²+X+1), also in the split case. One can see the two-dimensional block over this étale algebra directly by grouping the ordinary Fourier idempotents by inversion; the sum is defined over Z_p, and evaluation at the two conjugate characters gives the block.

Multiplication by the displayed eigenvalue has determinant 3Q(a,b). Its entry ideal is the same as that of the coefficients (a+2b,b−a) in the basis 1,ζ: the first column contains both, and the second is an integral linear combination. The coefficient change from (a,b) has determinant 3 up to sign, so the first local Smith valuation is m. The second follows from the determinant. The diagonal character condition is precisely a+2b≡0 mod 3.

For inert p≡2 mod 3, the binary quadratic norm Q is zero modulo p only when both a,b are divisible by p. On T_n the first possible pair is (p,0), (0,p), giving two factors. On B_n, write a=pa′, b=pb′. The diagonal condition forces a′≡b′ mod 3 so the smallest nonzero pair is (p,p), yielding binom(2p,p)/2 character pairs, with two factors each.

For split p≡1 mod 3, the norm-Euclidean Eisenstein ring represents p by Q(u,v) in the positive 60° sector. Uniqueness up to swapping follows from unique factorization: the norm-p elements are associates of one prime and its conjugate. The sector is the span of 1 and −ζ; the only symmetries retaining it interchange its two edges. Neither a zero coordinate nor equality occurs for p≠3. At this representation (u+v)²≤4p/3<2p. Any smaller or equal dimension with p dividing Q therefore must have Q=p, because Q(a,b)≤(a+b)². This proves the first torus dimension and multiplicity.

In the diagonal quotient Q must also be divisible by 3. Multiply u−vζ by 1−ζ to get (u−v)−(u+2v)ζ, already in the positive sector since u>v. The resulting unordered pair is (u−v,u+2v), whose sum is 2u+v. Its norm is 3p, both coordinates are positive and congruent modulo 3, and (2u+v)²≤4p<6p. Any tying or smaller dimension therefore needs Q=3p. Unique factorization again gives precisely this unordered pair. The first primary Smith factor is a unit, since p cannot divide both coordinates of a norm-3p vector, so each character pair gives just one C_p. The statement excludes the 3-primary part and does not identify the minority tori with an elliptic or Hodge problem.

The onset dimensions were also verified by direct integer norm enumeration at the 90 torus/base cases for primes below 200 other than 3.
