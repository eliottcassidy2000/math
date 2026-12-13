# The sparsest positive proper-coset knot test in a projective Paley group

Let L/Q be Galois with full group G=PSL2(F_q), where q≡3 mod 4. Put N=|G| and d=q(q−1)/2. At a good prime give weight d to the split class, weight 1 to the unique involution class, and zero elsewhere. Then RH for ζ_L is equivalent to the eventual lower bound
```
d θ_split(P) + θ_inv(P) ≥ 2P/(q+1) − C_L sqrt(P) log²(2P)
```
at split or involution primes P only. Their density (1+d)/N = (q²−q+2)/(q(q²−1)) is the sharp smallest among nonempty positive registers on proper cosets, with no signed subtraction. This is an exact arithmetic translation, not a lower bound on the prime score.

## The group geometry of the test

Place the projective involution i=(0,−1;1,0) and choose j=(a,b;b,−a) with a²+b²=−1. This equation is solvable by surjectivity of the norm from F_q(sqrt(−1)) to F_q. Then i,j square to −I and anticommute. Their projective images generate E=C2². Every projective involution lifts to a noncentral element of square −I. Such trace-zero determinant-one matrices are conjugate over GL2(F_q); multiplying a conjugator by an element of the nonsplit torus centralizer makes its determinant one, again by norm surjectivity. Thus all three order-two subgroups of E have conjugate images. With C=<i> projectively, induce the elementary [three-line partition inside E](dedekind_a5_petersen_dart_sparse_prime_knots.md):
```
3χ_(G/C)=reg_G+2χ_(G/E).
```
It gives the positive factor identity ζ_(L^C)^3=ζ_L ζ_(L^E)^2. Hence RH for ζ_(L^C) suffices, and RH for ζ_L implies it by Aramata–Brauer. The [one-sided weighted prime-knot lemma](dedekind_rh_one_sided_frobenius_coloring_knots.md) applied to G/C gives the claimed bound.

## Density and the normalization

In the projective group an involution has centralizer of order q+1: the determinant-one nonsplit torus and its reversing coset, divided by the central sign. The other nonidentity types have centralizer sizes q for unipotent, (q−1)/2 for split semisimple and (q+1)/2 for noninvolutory nonsplit semisimple; see [Bonnafé, structure of SL2(Fq)](https://link.springer.com/book/10.1007/978-0-85729-157-8). Thus the smallest nonidentity class of G is the involution class, of size N/(q+1)=d. Every nonempty register of orbits G/H with H nontrivial has positive weight on identity and at least one full nonidentity class. No positive combination of such registers can have smaller support density than (1+d)/N. G/C has exactly that support. Its fixed counts at identity and involution are N/2 and (q+1)/2, respectively. Divide by (q+1)/2 to get d and 1, and to get the principal term 2P/(q+1) from the one transitive orbit. For example q=7 gives weights 21 and 1 and density 11/84.

## A much smaller frame for the read, not for the permutation witness

The arithmetic identity uses cosets of C to witness positive divisibility. The observable weights themselves do not require that many physical slots. On the q+1 vertex switching frame, the scalar tr(M²) is q+1 at identity and −(q+1) at involutions; all other classes give 0,1,2. Hence a single signed quadratic statistic followed by a fixed class lookup computes the knot weight. One can also evaluate the class weight directly as a quadratic by the [full class-read theorem](projective_paley_quadratic_class_function_universality.md). This separates the size of the positive factorization witness from the size of the tournament observation. For comparison, allowing a free orbit or signed subtraction changes the density problem.
