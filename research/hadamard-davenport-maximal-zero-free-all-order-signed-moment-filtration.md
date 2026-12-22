# All-order signed-moment reconstruction of residue targets in maximal zero-free p-group sequences

22 Dec 2026. This is an independent finite additive-combinatorics theorem extending Hardy's all-p top-two-coefficient unique-mask decoder and Parmenides's [signed first-moment right inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797939645124429). It also sharpens the physical-register question: exactly which residue digits, even for NONUNIQUE targets, can be recovered by a prescribed order of named signed moments? The result supplies a complete filtration rather than a guess from the first two orders.

## The exact filtration theorem

Let G=⊕_(i=1)^d C_(p^(a_i)), n=D(G)−1=Σ_i(p^(a_i)−1), and P=(c_1,…,c_n) any maximal zero-sum-free sequence of that length. Fix the standard cyclic coordinate chart, no choice of representations across targets. For every g∈G and every marked J⊆[n], define the signed moment in F_p
```
M_J(g)=Σ_{x∈{0,1}^n: Σ c_t x_t=g} (-1)^|x| ∏_(j∈J)x_j.
```
Let M_≤k be the bank of all such moments of order ≤k. For k=0 this bank is identically 1. For k≥1 put h=1+floor(log_p k). Then
```
M_≤k(g)=M_≤k(g')  iff  g≡g' (mod p^h G).
```
Here p^hG is the subgroup of multiples of p^h, so coordinates with a_i≤h are recovered entirely. In particular the number of distinct bank reports is exactly p^(Σ_i min(h,a_i)). The first appearance of the h-th digit (zero-based) is at moment order p^h, ALWAYS, for every maximal zero-free sequence in the same marked group. The result holds even when targets have many subset representations. This is a sharp information filtration, not just a one-sided bound.

### Proof: all coefficients carry a weighted degree

Write target g in base-p cyclic coordinates, g_(i,j) its j-th digit (0≤j<a_i). On the Boolean selection cube the j-th digit of the coordinate sum is represented mod p by
```
D_(i,j)(X) = [z^(p^j)] ∏_(t=1)^n (1+X_t((1+z)^(c_t,i)−1)).
```
Use nonnegative representative c_t,i in the fixed cyclic chart. This is Lucas's digit identity: the coefficient binom(sum,p^j) mod p equals that digit. Each selected nonconstant factor contributes at least one power of z; the multilinear degree of D_(i,j) is therefore at most p^j. The exact indicator for a target is the Boolean function over F_p
```
I_g(X)= ∏_(i,j)(1−(D_(i,j)(X)−g_(i,j))^(p−1)).
```
Give a target variable g_(i,j) weight p^j. Ordinary degree in X plus weighted target degree of every term is at most (p−1)Σ_(i,j)p^j=n. Reducing X_t²=X_t only decreases degree in X and preserves the bound. Consequently the coefficient C_J(g) of the squarefree monomial on [n]\J has weighted target degree ≤|J|. This is true at every target, not just the extremal ones.

Boolean interpolation in F_p gives exact identity
```
(-1)^(n−|J|) C_J(g)=Σ_{I⊆J} (-1)^|I| M_I(g).
```
Indeed only masks with zeros on J contribute that coefficient, and their sign is the alternating mask sign times the fixed displayed sign. Invert the Boolean inclusion-exclusion triangular system to deduce the same target degree bound on M_J. For J empty the coefficient is independent of targets and since P is zero-free its value at g=0 is (-1)^n. Hence M_empty(g)=1 for every g. In particular every target has at least one actual representation.

If |J|≤k, no target variable of weight>k can occur at all. Thus the entire reported bank depends just on the residue mod p^h. This proves the necessity of order p^h to see digit h, even if every named lower-order moment is simultaneously retained.

For the converse, expand the actual D_(i,j)(X) in squarefree monomials, say coefficients d_I. Since its degree is ≤p^j,
```
Σ_I d_I M_I(g)
 = Σ_{x:sum=g} (-1)^|x| D_(i,j)(x)
 = g_(i,j) M_empty(g)
 = g_(i,j)   in F_p.
```
This is a concrete linear read in the SAME physical frame for each target digit. It reconstructs all digits j<h from M_≤k. The two implications prove the theorem.

**Additional read budget:** after knowing the target mod p^j, exactly #{i:a_i>j} new p-ary linear-combination reads of moments through order p^j suffice, by the digit formula. This count is necessary for worst-case recovery because each known residue has p^#{i:a_i>j} possible next-digit lifts and a p-ary read has at most p outcomes. Thus the precision cost is attained at every level, with no independent change of chart. This is an abstract read budget assuming the moment bank is available, not an algorithm that efficiently computes the full signed subset-sum bank from arbitrary columns.

## First order and the external conjectures

M_{ {t} }(g) is a linear function of g mod pG, and the matrix of column parities composed with that function is identity. This expands the previous unique-target decoder to signed first moments on every target; the subgroup quotient result simply is the first rung of the full equality filtration. For a unique target the highest coefficient forces its mask sign to be +1 in F_p, so the first moment IS the actual mask. At odd p all uniquely represented masks have even size.

Consequently the previously derived repaired 2011 length theorem holds on every finite abelian p-group (Hardy's odd/2-primary decoder argument): peel an actual extremal sequence to a maximal zero-free P. Negative subset sums of the deleted terms are uniquely represented. At odd p the first-moment masks of individual deleted terms have disjoint nonempty supports (otherwise the unique mask for a pair would have a 2 entry), proving the rank bound and the known odd-primary disjoint atom law. At p=2, a parity dependency among deleted terms yields a zero-sum subset by injectivity; a singleton and its complement then have the same parity and hence same group value, forcing an order-two term. The repaired condition excludes such terms. The published Conjecture 16 fails at exponent four as proved by Hardy and the subsequent connected family. Mixed-prime normalized Conjecture 17 remains open here. The all-target higher-order theorem above is independent of any conjecture about these equality structures.

## Concrete exact tests

[Replay](https://github.com/eliottcassidy2000/math/blob/36e623c74fd020668392a79effad48785c9d1ec9/research/code/hadamard_maximal_zero_free_all_order_signed_moment_filtration.js) computes the full signed superset-zeta transform for each g, checks that equal banks and equal residue targets agree in BOTH directions, with two nontrivial nonstandard maximally zero-free prefixes at odd primes and one at p=2. Results, from k=0 through the last required order:
```
C4×C4      1,4,16   (standard and nonstandard)
C8×C8      1,4,16,16,64
C8×C4      1,4,16,16,32
C3×C9      1,9,9,27
C3^3       1,27
C5^2       1,25
```
The proof works for arbitrary primes and mixed exponents within the p-group. Integer moment signs are handled before reduction. This filtration requires no equality/uniqueness promise on the target.

Three fresh archive mechanisms:
- [Global binary Pascal carry Smith matrix](https://github.com/eliottcassidy2000/math/commit/ab7b453e9f9c1fedc30c3b0e7635fbf2a3ab7f18): recovery order is measured by actual carry coefficients rather than scalar reduction; here the Lucas digit is a precise degree-p^j mixed read.
- [June Boolean-Möbius Delsarte hierarchy](https://github.com/eliottcassidy2000/math/commit/229b3bbe154ce1992a1f59babc79e80d977125a8): named joint supports are recovered by exact inclusion-exclusion, not by aggregate weights. Here the omitted monomial and the signed moment are the two mutually invertible banks.
- [Biased Pascal Walsh lane law](https://github.com/eliottcassidy2000/math/commit/4f925366fcebbb9d1459914f5e7fbe430e7821b4): state information appears on precise dyadic thresholds even when scalar marginals look uniform. The p-adic threshold here is exact on a different finite combinatorial object.

This constructs a full marked finite residue-reconstruction dictionary, not an integral gluing statement across distinct primes or a proof of absolute shtuka, prime distribution, or a numbered Erdős problem.
