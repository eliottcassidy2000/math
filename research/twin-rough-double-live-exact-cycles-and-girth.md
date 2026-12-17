# Double-live twin signs form paths and long cycles

The [large-prime concentration theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/1c89af8a41cfb4d2a6c45a831541ad2961537cd6/research/twin-rough-prime-conditional-root-concentration.md) treats all rows containing a live prime. For rows with a live prime on **each** side, the dependence can be described exactly, and the arithmetic rules out short cycles.

Fix a named residue r modulo an odd q and an octave X<n≤2X on odd starts. Condition on the random prime signs at primes dividing q or at most Y, where Y>sqrt(2X+2). Suppose 2qY≥X. Keep only the rows with two live primes, with an edge p→p' when n=a p and n+2=b p'. Here p,p'>Y, both coprime to q, and necessarily distinct. Any one p can appear at most once on the left and once on the right: on each shore its possible starts occupy one class modulo 2qp, with spacing >X. Hence the directed graph is a disjoint union of paths and directed cycles, counting two opposite edges between the same pair as a cycle of length two.

Write the conditional random sign of each edge e as σ_e ξ_p ξ_p', where σ_e is its fixed cofactor sign, and the ξ are independent live signs. On a path all the edge signs are independent fair signs. On a cycle of length k, they are uniform on the sign words with product ∏σ_e, and there are no other constraints. This is the incidence matrix over F₂; one can also recover the vertex signs from the edge signs and one free initial vertex bit on each connected component. For arbitrary real weights w_e, the exact conditional moment-generating function of the sum of the edge readings is

    ∏_e cosh(t w_e)
       · ∏_(directed cycles C) (1 + (∏_(e∈C)σ_e) ∏_(e∈C)tanh(t w_e)).

Indeed expanding each exp(t w_e σ_e ξ_p ξ_p') gives an even-incidence constraint at every live vertex, so in a cycle only the empty set and the entire cycle survive. This is the same cycle selection mechanism as the [exact bipartite sign code](https://github.com/eliottcassidy2000/math/blob/4032a7e025fa00f6bea77f20f446bcb3a15f6510/research/chowla-exact-bipartite-parity-codes-in-one-octave.md), but here every cycle must satisfy a separate size bound.

For a cycle of length k, label the rows in cyclic order so that n_i=a_i p_i and n_i+2=b_i p_(i+1). Multiplying cancels all live primes and gives

    0 < ∏_i (1+2/n_i) − 1 = (∏b_i−∏a_i)/∏a_i.

The numerator is a positive integer and ∏a_i≤(2X/Y)^k. The left side is ≤ e^(2k/X)−1≤4k/X for k≤X/2, as holds for a collection of odd starts in an octave when X is a positive integer. Consequently

    X ≤ 4k (2X/Y)^k.

In particular if Y≥X^α with α>1/2, each fixed k with k(1−α)<1 is excluded for sufficiently large X. Thus for α>2/3 all cycle lengths two and three are excluded, giving exact three-wise independence on the two-live subbank, uniformly in the frozen signs. More generally all joint moments below the first allowed cycle length agree with independent signs. This does not treat rows with only one live prime or no live prime, and it makes no claim about deterministic Liouville cancellation.
