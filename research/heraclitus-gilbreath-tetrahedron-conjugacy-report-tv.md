# Naming only the cycle types nearly erases the tetrahedron's dependence

The [based-permutation law](https://github.com/eliottcassidy2000/math/blob/65eef08c095a42269d445b725734fe629031dcdf/research/heraclitus-gilbreath-tetrahedron-full-permutation-return-law.md) makes the three Hamiltonian returns on K₄ almost maximally dependent for large symmetric-group palettes. If each read retains only its **conjugacy class**, the total variation distance to three independent class reads instead satisfies
```
TV = 1/2 + O(n^(-8)).
```
The product of the three signs accounts for the 1/2. The correction is real: the exact excess over 1/2 is 1980/720³ at n=6 and 1890/5040³ at n=7. It vanishes at n=3,4,5.

## The projected likelihood

Use independent uniform permutations a,b,c as the comparison measure, and regard their classes as observed. The marked likelihood is the square-count class function evaluated at c a^(-1)b. Its irreducible character coefficients are the Frobenius–Schur indicators by the character inner product. For S_n these are all +1 (the real orthogonal models of its irreducibles). Averaging separately over the three observed classes and applying Schur's lemma gives the exact projected likelihood
```
L(a,b,c)=Σ_λ χ_λ(a) χ_λ(b) χ_λ(c) / d_λ² .
```
Split off trivial and sign, leaving R. If the parity product is odd, L=0 identically since a square is even. On even triples L=2+R. Hence, using deficiency instead of absolute difference, the excess over 1/2 is E[1_even(-1-R)_+], and is bounded by E[R²]/4=Σ_(λ not trivial or sign) d_λ^(-4)/4.

## Stronger tail after removing the standard character

For n large, remove also the standard representation and its sign twist from R. On even triples these contribute
```
R_std = 2(F_a-1)(F_b-1)(F_c-1)/(n-1)²,
```
where F_g is its number of fixed points. If R_std<−1/2, at least two fixed-point counts exceed (n−1)/4: one negative factor has magnitude 1, while the other two positive factors must multiply to more than (n−1)²/4 and each is at most n−1 (three negative factors cannot meet this condition for n large). A uniform permutation has P(F_g≥h)≤1/h!, by the factorial moment E[binom(F_g,h)]=1/h!. The exceptional comparison probability is therefore smaller than any inverse power, and the deficit is at most one on it.

Elsewhere the deficit is bounded by (-1/2-R_tail)_+≤R_tail²/2. By orthogonality E[R_tail²]=Σ d_λ^(-4) over partitions with first row and column both ≤n−2. The [Liebeck–Shalev bound, as stated by Teyssier–Thévenin in equation (6.3)](https://arxiv.org/pdf/2411.04347#page=32), gives O(n^(-8)) on precisely that set. This proves the estimate even though the marked gap tends to one.

For finite replay, tabulate r(g)=#{x:x²=g}. For each class triple fix one representative a of the first class, sum r(ca^(-1)b) over all b,c in their classes and divide by the corresponding class-size product. Multiply the positive shortage below one by the three class sizes and add only parity-even triples to obtain the excess numerator with denominator (n!)³. This required 27, 125, 343, 1331 and 3375 class triples respectively for n=3,...,7. The parity case and coarsening are finite palette structure, not a prime-adjacency estimate.
