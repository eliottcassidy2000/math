# Reflected Pascal traces are odd disjoint-union generators

This closes the large-degree staircase for the [reflected binary collar problem](https://github.com/eliottcassidy2000/math/commit/54c116be35cf973dcb7d45d5a254f3526876bcdf) using the [Ellis–Sudakov 2-generator theorem](https://arxiv.org/abs/1010.4877), Theorem 4. For every sufficiently large Boolean degree j, the exact minimum number of differing wall reports at that degree on equal-endpoint binary strips is
```
F(j+1) = 2^floor((j+1)/2) + 2^ceil((j+1)/2) − 2 .
```
At that budget the fewest mismatched reflected pairs is exactly K/2^(j+1), for every number m≥j+1 of address bits, K=2^m. More generally, for sufficiently large budget t, with enough address bits, choose the largest j with F(j+1)≤t; the minimum is K/2^(j+1). The infinitely long binary model is settled in this sufficiently large range independently of the remaining finite gaps in small degrees. No claim that actual prime rows meet the binary prerequisites.

## The generating family is forced by a product identity

Recall that the report ANF is f(z)=Σ_S d(S)z^S with f(z+1)=f(z). Its truth-table support a is the reflected mismatch mask, by the binary Pascal transform. Select a top degree-j term and replace all other variables by one common additional bit; this gives n=j+1 variables, preserves the selected coefficient and origin zero, and cannot increase the report count. The top supports now comprise every (n−1)-subset, as seen from the degree-(n−2) shift equations (for degree one the conclusion is immediate).

Set b(T)=d([n]−T). Complement invariance says Σ_(V⊆T) b(V)=b(T) over F₂. Also b(empty)=0 and b({i})=1 for every i, by the preceding top-layer fact. On a ground set of n−1 elements, split off one i, and set c(T)=b(T), g(T)=b(T∪{i}). Then the binary zeta transform Z obeys Zc=c and Zg+g=c. Work in R=F₂[x_j:j≠i]/(x_j²). Z is multiplication by U=Π_(j≠i)(1+x_j). Since g has constant coefficient one, g²=1, as all nonconstant basis monomials square to zero and cross terms cancel. The key identity is
```
c g = (U+1)g² = U+1.
```
Thus for every nonempty T in the other variables, an odd number of ordered disjoint splits T=A disjoint-union B satisfy c(A)=g(B)=1. Equivalently every subset W of the n variables of size at least two has an **odd** number of unordered disjoint two-part splits into members of G={V:b(V)=1}: use any i∈W to order the part containing i. The parts are nonempty because c(empty)=0 and the other part contains i. Singletons already belong to G, so G is a 2-generator, and its cardinality is exactly the compressed report count.

This also gives a converse: choose any g with constant coefficient one and define c=(U+1)g. Then c has constant zero, Zc=c by U²=1, and Zg+g=c, so this produces exactly one such fixed family. Alternatively the singleton and odd disjoint-split conditions recover c g=U+1, then recover c by g²=1. The odd statement is stronger than mere existence of a split.

## Extremizers and all-scale numerical bounds

By Ellis–Sudakov, for sufficiently large n the minimum cardinality of any 2-generator is F(n), and equality is possible only for the nonempty subsets of either of two complementary blocks with sizes differing by at most one. Its two **power-set** blocks arise here as the omitted supports. Translating back, that polynomial is the indicator of the balanced pattern (ones on one block, zeros on the other) or its complement. It has degree n−1 and origin zero, and in m≥n bits has 2^(m−j) truth-table ones. The Reed–Muller weight bound used in the earlier note shows that this also attains the inverse minimum. Equality classifies the compressed extremizer; it does not claim that every pre-compression minimum in more variables uses only these variables.

At all n one has the simpler bound binom(s,2)≥2^n−n−1 for s reports: every subset of size at least two requires its own unordered disjoint pair. Combined with the basic truth-table weight bound, s reports require at least K/(binom(s,2)+log₂(2 binomial(s,2)+2)+1) input mirror mismatches whenever s≥2: indeed if M=2^n, then n=log₂ M≤M/2 for n≥2, whence M≤2(binomial(s,2)+1), and substituting this bound into M≤binomial(s,2)+n+1 gives the stated order K/s² (a weaker rounded denominator 2 binom(s,2)+2 is valid without logs). The clean strongest elementary bound can be kept implicitly as K/2^n, for n the largest integer with 2^n−n−1≤binom(s,2). Balanced witnesses show this has the right quadratic inverse exponent. The exact finite small-degree budgets 2,4,6,10,14,22 were proved separately and are not inferred from the sufficiently-large theorem.

## Archive trails

[Zeckendorf non-consecutivity](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8dc49950ab2098aaefad5) distinguishes legal disjoint selections from arbitrary subsets; here legal partitions have odd multiplicity. [Joint affine frieze ports](https://github.com/eliottcassidy2000/math/commit/85854bd75ed830fad12be7e63e3bb118f95c2d2a) expose a simplex charge invisible to pair marginals; here the product certifies every target subset rather than just the first incidence layers. [Moore reconstruction after eight omitted branches](https://github.com/eliottcassidy2000/math/commit/816aed3b89fe3e2e5d5967ccc5e6170d3ac6ec86) distinguishes exact liftability from the existence of a convenient cover. These are archive analogies, not prerequisites.
