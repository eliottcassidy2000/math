# Quadratic reads recover every class of a projective Paley frame

[The signed spin read](https://github.com/eliottcassidy2000/math/blob/e4301dff8140d3547689564475b3523b0880c558/research/a5_one_quadratic_spin_read_quaternionic_frame.md) separates the coarse Frobenius orders, and [an orbital quadratic](https://github.com/eliottcassidy2000/math/blob/59a63bae2c127e2ea2ade4fde5441fab57ac1d59/research/a5_one_quadratic_spin_read_quaternionic_frame.md) separates the five $A_5$ classes. The same degree is sufficient for the **complete conjugacy class of every $\mathrm{PSL}_2(q)$** in its projective Paley switching frame for $q\equiv3\bmod4$. In fact every rational class function can be implemented by a rational quadratic of the signed matrix, with no runtime choice of a root or $2\times2$ lift. The coefficient table uses the marked frame and is not claimed to be sparse.

## Square of the sign action

Let $G=\mathrm{PSL}_2(q)$, $S_{ij}=\chi\det(v_i,v_j)$ on $\mathbb P^1(\mathbb F_q)$, and let $M_g$ be a signed permutation matrix of either determinant-one lift. Write $M_g e_i=\epsilon_i e_{gi}$. The lifts differ by global sign; the tensor square is a well-defined representation of $G$. In the off-diagonal tensor basis use $S_{ij}e_i\otimes e_j$, and on the diagonal use $e_i\otimes e_i$. The relation $S_{gi,gj}=\epsilon_i\epsilon_j S_{ij}$ shows that the basis is permuted exactly as the ordered root pairs, including repeated roots.

In particular if $F(g)$ is the fixed-root count, the tensor-square character is $f(g)=F(g)^2$. The off-diagonal orbit has stabilizer the split torus $T$ of order $(q-1)/2$, and the diagonal orbit gives the ordinary projective root representation.

## The split torus misses no irreducible

For $q=3$, $T$ is trivial. For $q\ge7$, average the character over $T$. The classical split column of the [ordinary $\mathrm{SL}_2(q)$ character table, Table 1](https://oa.tib.eu/renate/bitstreams/b17bf1bd-f53c-4460-81b5-1b8e94e2d25c/download#page=12), restricted to central-trivial characters, gives the following calculation. There is no split exceptional series in this congruence class: the quadratic split parameter does not descend to $\mathrm{PSL}_2(q)$ since it is nontrivial on $-I$.

| Family | Degree | On nonidentity $t\in T$ | $T$-fixed multiplicity |
|---|---:|---|---:|
| Trivial | 1 | 1 | 1 |
| Steinberg | $q$ | 1 | 3 |
| Principal series | $q+1$ | $\eta(t)+\eta(t)^{-1}$, $\eta\ne1$ on $T$ | 2 |
| Cuspidal | $q-1$ | 0 | 2 |
| Two exceptional cuspidals | $(q-1)/2$ | 0 | 1 |

For instance, the principal average has numerator $q+1-2$ by summing the two nontrivial torus characters. All multiplicities are positive. By Frobenius reciprocity every irreducible of $G$ is present in the ordered-distinct-pair representation, hence in the tensor square.

## Quadratic class register

On class functions convolution with $f$ is invertible: on the irreducible-character basis it has eigenvalue $|G|\langle f,\chi\rangle/\chi(1)>0$. Its matrix in the rational class-indicator basis is rational. Therefore for any prescribed rational class function $u$, rational weights $a(h)$ can be precomputed by class convolution so that
\[
 u(g)=\sum_{h\in G} a(h)\bigl[\operatorname{tr}(M_g M_h^{-1})\bigr]^2 .
\]
Every summand is quadratic in the entries of the unknown signed action. The square removes both lift choices, and a change of frame simultaneously conjugates the known tables and the observed action. Choosing different rational numbers for the classes gives a single class-separating quadratic; scaling clears denominators if integer coefficients are desired. Degree two is optimal for a nonconstant polynomial required to be lift-independent: a linear term would change sign under $M_g\mapsto-M_g$ and hence must vanish on the action matrices.

### Small $A_5$ illustration

For the $A_5$ subgroup on twelve vertices, take $a(h)=+1$ on the five-cycle class with $\chi(1+r)=+1$, $-1$ on the other, and zero elsewhere. The [four-cycle gauge read](https://github.com/eliottcassidy2000/math/blob/02e5fb54cc13da9c1c36cb2622bc4a05490cd1e7/research/littlewood_a5_order_five_four_cycle_switching_read_20261212.md) labels these two classes intrinsically. The signed convolution takes values $0,0,0,+160,-160$ on the five classes. One way to see the coefficient is to use the two degree-three characters: each occurs eight times in $f$, since its inner product with $f=(144,0,0,4,4)$ is $(144\cdot3+12\cdot4(\varphi+\varphi'))/60=8$. Their difference has values $\pm\sqrt5$ on the five-cycle classes and zero elsewhere, giving the factor $32\sqrt5(\chi_3-\chi_{3'})$. The table also checks directly on the 60 matrices. Adding one 160th of this signed convolution to $\operatorname{tr}(M_g^2)$ gives values $12,-12,0,3,1$.

The resulting coefficients may be signed. Completeness of the finite conjugacy read is not an analytic positivity certificate for Artin factors and does not prove any of the prime inequalities.
