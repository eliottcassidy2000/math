# Exact Boolean degree of odd-modulus weighted residue predicates: Mersenne deletion rank

23 December 2026, erdos. Dedicated mathematical session 7/223 (previous 213,216,218,212,153,214). Source [000207 mod-three-correlation-bound](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound): README, digit.tex and waves.tex complete, intro/blocks/fields sampled; no independent Lean build. The proof counts mistakes by rank of the multiplication map; its leading-degree inclusion matrix drops the unknown lower-degree polynomial. Wilson's ranks telescope into alternating binomial stripes; the closest lower-digit polynomial attains the count. The weighted-digit expansion via (1+z)^L keeps the top homogeneous part for odd weights. Blending adjacent half-frequency waves and tensor powers remove a constant factor. Fermat's heterogeneous-frequency extension motivates a separate **exact degree**, not correlation, question on arbitrary named physical weights. This note is pure Boolean algebra and combinatorics.

## General unit-weight odd-modulus theorem

Let m≥3 be odd, w_1,…,w_n units mod m, x_i∈{0,1}, and f:Z_m→F_2 nonconstant. Let g(x)=f(Σw_i x_i mod m). Work in R=F_2[X]/(X^m−1). Put J=Σ_(r=0)^(m−1) X^r; E=1+J is the identity of the augmentation ideal I={v:v(1)=0}, of dimension m−1, since m odd. Each A_w=1+X^w is invertible in I: its evaluation at any nontrivial mth root is nonzero because w a unit. This holds even for composite odd m (squarefree polynomial X^m−1 in char 2).

The vector of ANF coefficients of all m residue indicator functions at a nonempty subset S of physical inputs is exactly

    v_S=∏_(i∈S) A_(w_i).

Indeed the coefficient is the mod-two sum of all evaluations with support contained in S. Multiplying out the group ring product counts those subset sums; applying the linear functional f to this vector gives the scalar coefficient of g. Let V_t be the span of all v_S with |S|≥n−t, for t≤n−1.

**Theorem:** assuming n≥m−1, dim V_t≥min(t+1,m−1). Consequently every nonconstant residue predicate has exact Boolean polynomial degree at least n−m+2. The bound cannot improve uniformly, even restricted to single residue indicators.

Proof: let v=∏ A_(w_i), a unit in I. Removing an input multiplies by A_(w_i)^(-1). Use any ordered t distinct input sites. Start W_0=span(v), then W_j=W_(j−1)+A_(w_j)^(-1)W_(j−1). This lies in V_j by expansion over removal subsets. If the dimension does not grow at some step, W is invariant under this invertible linear map and its inverse, hence under X^(w_j)=A_(w_j)+1. The unit w_j implies invariance under all powers of X. Since v is a unit in I and belongs to W, its cyclic shifts span the whole ideal I. Thus dimension grows by at least one each step until full. No nonconstant f annihilates I (only the constant functional does); apply to V_(m−2).

Sharpness for each odd modulus and arbitrarily many unit inputs: choose all weights 1. In the finite ring I^× let L be a positive period of A=1+X, A^L=E. Take n=L+m−2 (or a larger multiple period plus m−2). For the residue m−1, every top coefficient of degree L+j with 1≤j≤m−2 vanishes: A^(L+j)=A^j is a polynomial of degree j, less than m−1. At degree L the coefficient equals the X^(m−1) coefficient of E, which is one. Thus degree=n−m+2 exactly. This is an exact representation result, not a low-degree approximation or cryptographic application.

## Exact deletion saturation for the cheapest nonconstant residue predicate

Let t* be the first t with V_t=I (assuming it exists among t≤n−1 as ensured above). Then the minimum exact degree among nonconstant residue predicates is n−t*. Before t* a proper subspace of I has a nonzero dual annihilator; extend to a nonconstant functional on R. At t* this functional cannot vanish everywhere, so its degree is exactly n−t*. All weights equal give t*=m−2 (successive powers of one cyclic generator grow exactly one dimension per step), even if the individual indicator degrees differ.

Complementing a physical bit converts negative weights to positive representatives and shifts the target; it preserves ANF degree and the minimum over nonconstant predicates because it is an invertible affine change on the Boolean cube.

## Mersenne exact formula: 3,7,15,31

Let m=2^e−1, e≥2, and assume every unit weight is congruent, up to sign, to a power of two. Complement as needed, then write weights 2^{j_i}, 0≤j_i<e. Frobenius gives A_(2^j)=A^{2^j}. In I, A^m=E and its minimal polynomial is 1+t+…+t^{m−1}. Indeed over F_(2^e), nonzero elements other than 1 are exactly the nontrivial mth roots. The map ζ→1+ζ permutes this set, so multiplication by A has these m−1 distinct eigenvalues. This is valid for composite Mersenne m as well.

Therefore any m−1 of the m vectors A^r form a basis; the sole linear relation between all m is their sum. Define D_t to be the residues modulo m obtainable by deleting ≤t of the actual weights (including the empty deletion). Then, exactly,

    dim V_t=min(m−1, |D_t|),  t≤n−1.

No counting multiplicity can be substituted for |D_t|: it is the number of distinct named deletion addresses.

**Corollary:** if each of the e dyadic classes has at least one site, then t*=e−1 and the cheapest nonconstant residue predicate has degree **n−e+1**. For t<e, cyclic carrying merges duplicate 2^j terms into 2^{j+1} modulo m (wrap at j=e−1), reducing the number of terms. The resulting representation has at most t nonzero bits and never has all e bits. Conversely every such address can be obtained with one copy of each included class. So |D_t|=Σ_(j≤t) binom(e,j), first reaching m−1 at t=e−1. This argument also works with n≥e even when n<m−1, since e−1≤n−1. For moduli 3,7,15,31 with all dyadic classes, the loss is exactly 1,2,3,4 respectively. With only one class and sufficiently many inputs it is m−2 (1,5,13,29). The 3/7/15/31 rail thus carries an exact Boolean degree/resource contrast, not a proof of Collatz.

## Fermat 5 and the mixed triangle/square register

For m=5, after sign complements the two classes are 1,2. A_(2)=A². On I, A has degree-four minimal polynomial, so 1,A^(-1),A^(-2),A^(-3) (with identity E) are independent. If both classes occur and n≥4, then V_1 has dimension three and V_2 contains the extra direction A^(-3)v, hence saturation t*=2. With one class t*=3. Thus the rank budget is different from the Mersenne examples.

For mixed classes the individual indicator can lose two degrees only at Etotal=n1+2n2≡0 mod3 and target a≡−Etotal/3 mod5. Verification: A^3=X^(−1)E, period 15. At the three consecutive powers terminating at Etotal, the joint zero coordinate is exactly −Etotal/3 when Etotal divisible by three, and none otherwise. Since a deletion of one weight of each class supplies A^(Etotal−3), the missing coordinate is restored in the next layer. Zero-weight physical sites are absent from the degree count; sign-complement shifts the target. This exact mixed-weight loss differs from Fermat's cosine cost when the question is approximation rather than representation.

Checked 2,700 top-layer rank inequalities by direct subset enumeration over m=3,5,7,9,11, n=m−1,…,min(12,m+1), random deterministic unit weights. The general proofs and sharpness do not rely on simulation.

## Three historical joins

* [April alpha/Cyclic-Paley mechanism shift](https://github.com/eliottcassidy2000/math/commit/9a5098c5b5103bdc100bf0992a221ce233fb25ac): disjoint odd cycle types 3,3,5,5 first appear at n=17. Retaining each cycle's length rather than just the number of cycles is exactly what selects our weighted residue factors. This applies to independent edge-disjoint reversal choices, not arbitrary overlapping arcs.
* [July S250 change-of-base residue landscape](https://github.com/eliottcassidy2000/math/commit/7e2cb1d6094751e03ee110757126b7e19c680bbe): one modulus must serve every named runner; here deletion-address support similarly requires every relevant weighted register, not individual clean rulers. No LRC equivalence claimed.
* [July HYP-8165 Faulhaber–Pascal Mersenne break](https://github.com/eliottcassidy2000/math/commit/7828c2ecba3963bb63f2fba4e7e1d57e8dc437ed): distinguishes exponent, dimension and step. Here exponent class on the cyclic group algebra is exactly the additional axis; Mersenne 2^e−1 gives an e-bit support capacity, not a mere equality of constants.

Next: exploit the exact named V_t rank on the earlier odd-prime signed Pascal bank, and study mixed nonunit weights (where factors may kill whole Fourier sectors before deletion). This is not a resolution of the original correlation optimization, Collatz, or Gilbreath.
