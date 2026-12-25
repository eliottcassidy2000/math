# Signed Pfaffian cofactor deck: exact global inverse and local Smith depth

Extends [the module substitution Pfaffian collision](https://github.com/eliottcassidy2000/each-problem/commit/f0b4acc46f76269c41b7e9575f2f8668ac6ffd61). Here S is the skew adjacency of a labelled even-order tournament, with entries ±1 off the diagonal and zero diagonal.

## Universal inverse from two-deletion signed deck

Write n=2m>=4 and P=Pf(S). It is odd because modulo 2 all perfect matchings contribute one and their count (n-1)!! is odd. Thus S is nonsingular over Q. Form the skew signed Pfaffian cofactor matrix C with upper entries
```
C_ij=(-1)^(i+j) Pf(S with i,j deleted), i<j,
```
using the common ascending label order and extending by skew symmetry. The Pfaffian cofactor identity gives C=P S^-1. For example differentiate Pf(S)^2=det(S) with respect to the independent skew entry S_ij, or expand the Pfaffian along one row to obtain SC=PI.

Consequently the full signed two-deletion deck reconstructs every labelled tournament **up to global converse**, without any module hypothesis or need to mark the full Pfaffian. Compute C^-1=S/P; all its off-diagonal absolute values are the same reciprocal 1/|P|. Rescaling by its reciprocal gives S or -S. In fact C(-S)=(-1)^(m-1) C(S), so if n=0 mod4 the signed deck uniquely determines S; if n=2 mod4 it determines precisely the two converse possibilities. Adding the signed full Pfaffian resolves the latter since Pf(-S)=-P when m is odd. The n=2 deck is constant and still determines the unique converse class.

The same inversion works modulo any odd prime power with P a unit (and modulo 2^a with a>=2, where P is always a unit); the sign entries ±1 remain distinct. Up to global sign the inverse is determined by taking ratios with one named nonzero off-diagonal entry. Thus a mod-4 signed cofactor deck alone determines the entire converse class for every even-order tournament. At modulus2 the signs collapse.

## Exact p-adic depth

Over Z_p, the alternating Smith reduction of S gives nonsingular block diagonal d_i J, i=1,...,m, under integral congruence, where J=[[0,1],[-1,0]], v_p(d_i)=lambda_i and lambda_1<=...<=lambda_m. This reduction is elementary: choose a nonzero entry of least valuation as the first alternating pivot, clear remaining row/column by its unit-divisible multiples, then iterate. Unit changes preserve the resulting Smith valuations. Put L=v_p(P)=sum lambda_i.

Since C=P S^-1, its Smith valuation multiset is **(L-lambda_i) each twice**, in reverse order. This directly gives the image sizes modulo p^a, and, conversely, from the full cofactor Smith values one recovers L by summing one from each pair and dividing by m-1, then all the original lambda_i. This is a true arithmetic duality, not a path-homology inference.

Over F_p, p odd:
* if S is invertible, C is invertible;
* if S has nullity two, C has rank two and image exactly ker S;
* if S has nullity >=4, C is zero.

Indeed in the first integral normal form formula, L-lambda_i=0 for a nonunit S precisely when only a single block has positive valuation; SC=PI then proves the kernel image identification. All cofactors vanish when there are at least two positive blocks. This explains why a cofactor deck at one bad prime can lose nearly all orientation information even though the integral cofactor deck reconstructs the whole tournament. At p=2 the alternating pivots are units, but reducing all signed entries mod2 loses orientation anyway.

## Strong absolute-deck collision not even switching-equivalent

Take the exact source's five-site strong quotient mask 10 and C3, and inflate each by even transitive blocks to the same even n>=10. As the source proves, both have Pf=+1 and H1 respectively 0,Z. Every two-site principal deletion has absolute Pfaffian one: its coarse odd-fiber register has either zero or two odd blocks. Thus the absolute two-deletion decks agree, even including the full Pfaffian.

These two families are not even equivalent under diagonal sign switching, relabeling and converse. Under S↦D S D (D diagonal signs), the magnitude of every principal Pfaffian is preserved, as under converse. The C3 inflation has every four-site principal Pfaffian of absolute value one, since only zero or two odd blocks can occur. But the mask-10 quotient has Pfaffian -3 after deleting vertex 1 and +3 after deleting vertex 4, in ascending zero-based order. Its even-fiber inflation supplies four-site selections with one vertex from each of the corresponding four blocks, so has a four-site absolute Pfaffian three. This is a switching-invariant separator for the collision, not just distinct path homology.

## Archive lenses

[KPS March Pfaffian/path strata](https://github.com/eliottcassidy2000/math/commit/745d2f9883cfe5fe780a1d374e670b98d86d2dd7) raised the separation question. [Marked Fibonacci Smith](https://github.com/eliottcassidy2000/each-problem/commit/98a78038d5b8e806a07fa134d7e73b295e64e0ed) and [tanh signed coefficient staircase](https://github.com/eliottcassidy2000/math/commit/44768076a578de26d8ed85376615372dcfd7c765) separate real invertibility from finite-place depth. The Pfaffian duality preserves an exact skew matrix, whereas absolute minors erase the sign gauge, and the full unsigned deck still loses topology. No assertion for odd-order cofactor registers or specialized maximizer profiles follows.
