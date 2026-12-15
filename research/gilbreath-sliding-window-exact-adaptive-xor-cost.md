# Exact adaptive parity cost for repeated equal-width wall tests

Let F(n,w) accept a binary tape of length n if every window of w consecutive positions contains a one (1 ≤ w ≤ n). Put r=n mod (w+1). The optimal worst-case adaptive parity cost, even when arbitrary XORs are legal, is **n if r=w, and n−r otherwise**. The optimal nonadaptive parity cost is always n. This quantifies the effect of a repeated separator window without replacing the marked prime gap hypotheses by periodicity.

## Proof

Use y_i=1+x_i over F₂. The acceptance polynomial is the multilinear reduction of the product over windows I of (1+∏_{i∈I}y_i). The change of variables preserves total degree in both directions. For a monomial with support B, its coefficient is the parity of the window subfamilies with union B. These choices factor over the contiguous blocks of B.

For a block of length L≥w, the first and last windows are forced. Each step between selected starting positions must be at most w: equality is allowed, because those windows abut and have no uncovered position between them. Thus the coefficient for that block is P(L−w), where P(0)=1, P(t)=0 for t<0, and P(t)=Σ_{i=1}^w P(t−i) for t>0, modulo two. Adding adjacent recurrence equations gives P(t+w+1)=P(t) for t≥0. The initial period is 1,1 followed by w−1 zeros. Hence each block must have length 0 or −1 modulo w+1. A shorter positive block is never produced.

If r=0 or w, the whole tape qualifies. Otherwise, one block of length n−r gives a monomial of degree n−r. Suppose a larger support has size B=n−r+b with 1≤b≤r. To obtain B≡b mod (w+1), it needs at least w+1−b blocks of length −1 mod (w+1), requiring at least w−b omitted positions between those blocks. But only r−b are available, a contradiction.

The [earliest-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/787e5d233952563c24528c2900b7b03cedf2013d/research/gilbreath_all_interval_charts_optimal_adaptive_xor_endpoint.md) converts this degree to exact adaptive parity cost; it applies a coordinate read, so arbitrary parity reads cannot improve it. Every position is essential: take a window containing it, make that position the window's only one, and set all positions outside the window to one. Monotonicity then precludes any nonzero translation symmetry, so a fixed parity bank has full rank. Direct truth table plus Boolean Möbius transform reproduces the formula for all 120 pairs 1≤w≤n≤15.

## Connections and scope

As in the seminar's four-vertex XOR chart, keep the union support marked before reducing multiplicity modulo two: an even count and no history have the same parity but different witnesses. The actual cancellation here is in the compositions of a distance, not in the heights of the Gilbreath array. The equal-window chart does not show that Gilbreath's actual prime walls have the required caps or a repeated interval structure.
