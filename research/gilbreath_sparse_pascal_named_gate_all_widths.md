# Exactly which named Pascal rows detect sparse odd inputs

This extends the [two-input dyadic gate test](https://github.com/eliottcassidy2000/abstract-structures/blob/07262100c90bdc5762406d4df3cb3219e43cb439/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md) to every width and every sparsity. It is a deterministic parity audit, not a claim that prime half-gap tapes satisfy a given sparsity.

For width N let P_(t,i)=1 if i is a binary submask of t, and zero otherwise, over F₂, for 0≤i,t<N. The vector Px is the named left-edge parity readings of the raw tape x. Define
```
w_N(t) = #{i<N : t is a submask of i}.
```
Then a collection of named rows detects every nonzero tape with at most k ones **if and only if it contains every row t with w_N(t)≤k**. Thus the optimal set is itself unique. More generally, with rows omitted from a nonempty set S, the least weight of any nonzero tape invisible to the observed rows is exactly min_{t in S} w_N(t).

## Inverse columns and a Boolean leading-term bound

P is its own inverse. The interval from i to t in the subset lattice has 2^j elements, where j is the number of bits in t absent from i. Every intermediate integer stays below N. Thus the off-diagonal entries of P² vanish and its diagonal entries equal one. An invisible tape is therefore x=P y for a nonzero y supported on S. The individual column P e_t has weight w_N(t) and is invisible when row t is omitted. It remains to rule out a cancellation that beats every used column.

Regard the index set D={0,…,N−1} as a downward-closed subset of the Boolean cube. The tape P y consists of evaluations on D of the Boolean polynomial f(X)=Σ_t y_t X^t, where X^t is the squarefree monomial on the set bits of t. The monomials indexed by D are independent as functions on D by triangular evaluation. Monomials outside D vanish there.

Choose the leading monomial X^u of f in graded lex order. For every v in D containing u, multiply by X^(v minus u) and reduce squares to first powers. The leading term of this product as a function on D is X^v. Indeed the leading term multiplies without overlap. A competing monomial either overlaps the multiplier, which lowers its degree below that of X^v, or multiplies without overlap and stays earlier in the order. Deleting terms outside D cannot discard X^v. These products have distinct leading terms, so there are w_N(u) independent functions, all supported on the support of f. The dimension of functions supported there is its cardinality. Hence weight(x)≥w_N(u)≥min_{t in S} w_N(t), as claimed. The same proof works for the subset-zeta matrix of any finite Boolean downset.

## Counts and decoding

For N=2^r the mandatory rows are exactly the rows missing at most floor(log₂ k) address bits, giving Σ_{j=0}^{min(r,floor(log₂ k))} binom(r,j) for k≥1. At N=13, k=4, the eight necessary and sufficient zero-indexed rows are 3,5,6,7,9,10,11,12. A separate consequence: to reconstruct the entire tape when it has at most k ones, use precisely the same rule with threshold 2k, since every vector of weight at most 2k splits into a difference of two vectors of weight at most k. The audit selects actual named rows, not arbitrary linear combinations.

An exhaustive integer replay checked all 2,097,130 nonzero coefficient vectors over widths N=1,…,20, including the truncated cubes, against the stronger claim that the resulting weight is at least the lightest column used. The proof does not impose those finite limits. Neither the sparsity test nor the exact radius provides sparsity of anchored prime cones by itself.
