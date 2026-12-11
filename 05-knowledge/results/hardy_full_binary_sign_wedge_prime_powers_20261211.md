# The raw binary sign wedge has one missing direction at every prime power

The [full signed wedge](hardy_full_signed_wedge_all_moduli_20261211.md) uses zero and tie marks. Here we compute the rational rank of the **raw binary negative bit**, counting the centered even tie as negative and zero as not negative. At M=p^e>2 put n=floor((M−1)/2). The n×n sign tile G has zero row and column at 1, and **no further rational rank loss**. Its trimmed (n−1)-square minor has absolute determinant
```
|det G_trim| = 2^(1−n) |det E| ×
   1                              if p=2 or e=1,
   (1−p^(1−e))^(e−1)              if p is odd and e≥2.
```
Here E is the marked ±1/0 array, whose determinant has the [explicit character factorization](hardy_full_prime_power_wedge_signed_determinant_20261211.md). Rational invertibility of the trim does not imply binary invertibility. In particular M=16 has determinant magnitude 8.

## Reduce the problem to a small layer matrix

Let P be the matrix of layer indicators, one column for each p-adic valuation present. Let K record the correction on pairs of layers: for odd p it is 1 if i+j≤e−1, zero otherwise. At p=2 it is 1 if i+j≤e−2, 2 if i+j=e−1 (the tie), zero otherwise. Then 2G=PKPᵀ−E. Put C=Pᵀ E^(-1)P. Adding a rank-one all-ones perturbation tJ to E−PKPᵀ and using the determinant lemma gives
```
det(E−PKPᵀ+tJ) = det(E) det(I−KC+t J_layers C).
```
On the left the coefficient of t, up to sign, is 2^(n−1)det G_trim, because the first row and column of G are zero. Thus only the small compression C is needed.

## Layer compression for odd p

Write h_f=φ(p^f)/2 for f≥1 and h_f=0 otherwise, and W_f=h_f−h_(f−1). After the signed inverse-column permutation from the marked-wedge proof, an odd character of conductor p^f contributes on layers 0,…,r=e−f. The block is s_(conj χ) diag(p^i) A_r, where A_r(i,j)=[i+j≤r]. Its inverse lies on two diagonals:
```
(A_r^(-1))(j,i) = [i+j=r] − [i+j=r+1]   (0≤i,j≤r).
```
Projecting a constant indicator in layer i to the character vector gives s_(conj χ)/h_(e−i). Summing the output on layer j after undoing column inversion gives s_(conj χ) as well: the inverse representative changes both the sign and the character sign together. Thus one of these half-sums cancels the matrix scalar and p^i h_(e−i)=h_e.

The sum of half-sums over odd characters of exact conductor p^f equals W_f: for all odd characters at that modulus, only representative 1 contributes to the character sum; each imprimitive half-sum agrees with its primitive value. The negative inverse diagonal only occurs for i,j≥1. Consequently
```
C[i,j] = (W_(e−i−j) − [i,j≥1] W_(e−i−j+1))/h_e.
```
Summing rows with K telescopes. For j≥1 one gets (K C)[i,j]=W_(i+1−j)/h_e. Also (KC)[0,0]=1 (the sum of W_f), and row zero of KC has no other nonzero entry. Since row zero of K is the all-ones vector, J_layers C has each row equal to the first coordinate row vector. Thus the perturbed matrix has first row t e₀ᵀ and the remaining lower-triangular block has constant diagonal 1−W₁/h_e = 1−p^(1−e). This gives the stated determinant (the block is empty at e=1).

## Layer compression for p=2

At a given layer the half-sum of an odd character vanishes unless the character is primitive there. Therefore a constant indicator can enter a conductor-f block only on layer i=e−f and can leave for another constant indicator only on layer j=e−f. But the inverse marked block has support i+j=e−f, the pure reversal. Both requirements hold only at i=j=0. Summing the primitive half-sums at depth e gives h_e (all imprimitive half-sums vanish), and the same normalization as before gives C=e₀e₀ᵀ. Thus KC and J_layers C both equal the all-ones column times e₀ᵀ. The determinant on the right is simply t times det E.

## Integer checks

Exact fraction-free elimination confirms the formula for every prime power between 3 and 130, including |det G_trim|=1,8,410,912,8192,270532479 at M=9,16,25,27,32,49. The proof uses only a layer matrix after the character calculation; it makes no assumption on binary rank or on arbitrary mixed composite moduli.
