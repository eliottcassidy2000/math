# The rational diagonal descent has a complete polarization-type dictionary

**Proved.** Let E₁,…,Eᵣ be elliptic curves over a number field K with Hom_K(E_i,E_j)=0 for i≠j, and let C be a K-rational cyclic subgroup of order n in W=∏E_i whose projection to each factor has order n. Set S=W/C and r≥2. The K-rational polarization types on S are exactly
$$
(d_1,\ldots,d_r),\qquad d_i\mid d_{i+1},\quad n d_1\mid d_2 .
$$
The unique rational polarization of least degree, as a polarization morphism, has type (1,n,…,n) and degree n^(2r−2). In particular on [Nemenyi’s rational unpolarized Sunrise descent](https://github.com/eliottcassidy2000/math/commit/4c157a7d54a316c09efb43a019412278372e957c), n=3 and r=2: the smallest rational polarization is (1,3) of degree nine, and rational types are exactly (d₁,d₂) with 3d₁|d₂. This is about that explicit descent model, not a classification of its unrelated forms or geometric principal polarizations.

## All rational forms come from the individual quotient curves

Write π:W→S and C_i for the projection of C to E_i. A K-rational polarization pulled back along π has diagonal form with positive integer entries a_i relative to the elliptic principal forms, because all off-diagonal Hom groups over K vanish. Its kernel must contain C, so n|a_i for every i. Conversely put a_i=n b_i with b_i>0. The product of the individual isogenies E_i→E_i/C_i kills C and factors as
$$
W\xrightarrow{\pi} S \xrightarrow{\sigma}\prod_i(E_i/C_i).
$$
On the latter product take the product polarization with weights b_i and pull it back along σ. Its pullback to W is exactly the original diagonal form with entries n b_i. This produces a polarization over K, even as a pullback of a rational product line bundle, without a separate descent issue for the line bundle. The map taking a polarization on S to its pullback on W is injective as a map of polarization morphisms: π has a rational inverse in the isogeny category. Thus positive integer weight vectors b_i give the complete list.

## Smith calculation

Over the complex numbers choose a symplectic basis e_i,f_i of each elliptic lattice such that e_i/n represents the i-th component of a chosen generator of the diagonal subgroup. This is possible because that component is primitive modulo n; SL₂(Z) acts transitively on primitive vectors modulo n. The lattice of S is obtained by adjoining (e₁+⋯+eᵣ)/n. Replace e₁ by this vector, keeping e₂,…,eᵣ and all f_i. The alternating pairings between the two blocks form the r×r integer matrix
$$
M=\begin{pmatrix}
b_1&b_2&\cdots&b_r\\
0&nb_2&&0\\
\vdots&&\ddots&\\
0&0&&nb_r
\end{pmatrix}.
$$
There are no within-block pairings. The polarization type is given by the Smith factors of M, equivalently by the [elementary divisors of the alternating form](https://lematematiche.dmi.unict.it/index.php/lematematiche/article/download/1504/1032/5028#page=3).

A nonzero k×k minor using the first row is ±n^(k−1) times the product of its k chosen column weights. Every k-element set of columns occurs this way: diagonal rows use all but one column, using column 1 as the exception if present. Minors without the first row are multiples of the same kind of product. Thus the k-th determinantal divisor is n^(k−1) times the corresponding divisor of diag(b_i). If its Smith factors are s₁|⋯|sᵣ, the descended type is
$$
(s_1,n s_2,\ldots,n s_r).
$$
Conversely any type in the statement is obtained by choosing (b₁,…,bᵣ)=(d₁,d₂/n,…,dᵣ/n). The degree is n^(2r−2)(∏ b_i)², uniquely minimized at every b_i=1. For the two Sunrise elliptic factors, the formula reads (gcd(b₁,b₂),3 lcm(b₁,b₂)).

## Exact replay

For r=2,3,4, n=2,…,7 and every b_i∈{1,…,5}, computed integer minors of the pairing block and compared all 17,550 determinantal divisors to the formula. The computation does not assume a particular realization of the cyclic subgroup beyond its primitive projection at every factor.
