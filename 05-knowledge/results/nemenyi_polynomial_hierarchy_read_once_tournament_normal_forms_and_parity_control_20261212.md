# Alternation research track: exact read-once controls, not a PH separation

The ordinary polynomial hierarchy PH is the union of its bounded-alternation levels. The conjecture is strictness at every finite level. If Σ_k^P=Π_k^P at some level k≥1, one can merge a leading quantifier block with a predicate of the same starting kind, and inductively remove all higher alternation. Adjacent-level collapse likewise gives a finite collapse. Neither a restricted-formula lower bound nor a relativized separation settles the unrelativized question.

## Read the method, not just its outcome

[Stockmeyer's polynomial-time hierarchy paper](https://research.ibm.com/publications/the-polynomial-time-hierarchy) keeps the representation of the underlying word problem explicit. [Rossman, Servedio and Tan](https://arxiv.org/abs/1504.03398) use **random projections** selected to preserve the alternating target while simplifying shallower competitor circuits; a projection can identify variables as well as fix them. The resulting average-case lower bound on the explicit functions is strong enough to give an infinite PH relative to a random oracle almost surely. It is not a separation without an oracle. The proof move to reuse is to find one distribution that preserves the witness and shrinks its competitors, not merely to count alternation symbols.

As another negative control, a [December release](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md) reports a claimed refutation of ETH and arithmetic-circuit separations in separate papers. Subexponential time is not polynomial time, arithmetic circuit size is not a Boolean quantified predicate, and neither claim can just be substituted for a PH separation. Keep the input model and verification status on the record.

## An exact marked-tournament benchmark

Choose N distinct unordered edges in a sufficiently large labeled tournament and let their orientations be independent input bits. Other edges can be fixed. Take a read-once tree of AND and OR gates over these bits, using each once. For a subtree T, let A(T) count its minimal true assignments and B(T) its maximal false assignments in the coordinate order.

- At a leaf, A=B=1.
- At AND, A is the product of the children's A counts and B their sum: for a maximal false assignment, exactly one child is maximally false and all others are all-one.
- At OR, A is the sum and B the product, by the dual argument.

For a monotone function these are the exact minimum DNF term count and minimum CNF clause count, even allowing negated literals. Indeed any DNF implicant covering two distinct minimal true inputs would cover their bitwise intersection, which is false. The terms fixing the one-sets of the minimal true inputs attain the lower bound. Apply duality without changing the number of leaves for CNF.

For OR_a AND_b OR_c the exact minimum sizes are a c^b terms and b^a clauses. Taking a=b=c=m gives a depth-three read with N=m³ leaves but both exact depth-two normal forms have exp(Ω(N^(1/3) log N)) size. This is an exact depth boundary on one explicit carrier. It does not say that a polynomial-time verifier cannot compute the function: evaluation of that very tree on the explicit input is linear.

## What the proper marginals forget

The coefficient of the full monomial in the unique real multilinear expansion of any such tree is ±1. A leaf has coefficient one. For AND, the full coefficient multiplies across disjoint blocks. For OR use 1−∏(1−F_i); again only the full product contributes. Consequently the full parity Fourier coefficient has absolute value 2^(−N). Every real degree≤N−1 polynomial has uniform approximation error at least that large by testing against parity. Removing that Fourier term attains equality. Uniform even and uniform odd orientation assignments agree on **every proper marginal** yet differ in acceptance probability by exactly 2^(1−N). Even this comparison does not give a constant distinguishing margin. It is an exact small gluing failure, not a lower bound for arbitrary circuits.

This is the same bookkeeping distinction as the repo's [ternary tetrahedral read lattice](https://github.com/eliottcassidy2000/math/commit/de5b721132cf4eb13dc8f05a18252abe09de68e8): list the projections, the hidden direction, and the norm of the error separately. The two models are not identified. An honest next step is to subject the marked formula to tree-preserving projections and measure how much it simplifies an explicit competing circuit model, before asking what an oracle reduction or a nonrelativizing argument actually needs.
