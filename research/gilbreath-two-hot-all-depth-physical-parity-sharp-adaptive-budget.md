# Two hot sites, all depths: exact once-only adaptive pooled budget

The [two-hot stencil](https://github.com/eliottcassidy2000/abstract-structures/blob/6ff499c022093dbb3349d41d1fb3b1f079f6cc89/concepts/guarded-computation/gilbreath-two-hot-wall-handoff-three-xor-reads.md) separates terminal correctness from keeping every wall depth correct. For the all-depth detecting problem, promise a binary tape of n sites with at most two hot sites and ask only whether it is zero. With one wrong pooled XOR, and no repeated parity form, the exact adaptive cost for n≥3 is, with d=ceil(log₂(n+1)),
```
d+2 if n+1 ≤ 2^d−d;
d+3 otherwise.
```
Thus the last d−1 widths in each dyadic address group need an extra read; n=8 needs 6, while n=15 needs 7. The [terminal-wall test](https://github.com/eliottcassidy2000/math/blob/9e5bb79c6a6eecb371d51de0879a6e334ef3943b/research/littlewood-gilbreath-two-hot-terminal-adaptive-parity.md) is a different decision problem. These are pooled reports, not literal named cells.

## Lower bound: the zero transcript asks for two colorings

In the first d clean queries on the all-zero branch, the n site-columns together with a dummy zero label must be distinct to certify zero: otherwise an undetected singleton or pair survives. This proves the clean depth floor (and the argument using three possible two-reply suffixes gives robust depth ≥d+2). In a d+2 protocol, apply this to the first d queries, since the two-query suffix cannot distinguish opposite honest candidates.

Now a nonzero tape whose first d true replies are a unit vector can mimic all zeros on that prefix using up its lie. The true zero can still use a lie among the two remaining replies, leaving only suffix 11 available to such a nonzero tape. Hence the last two query forms on that suffix must each output 1 on every such tape. In terms of the d-bit column labels S, each form is a vertex coloring with dummy 0 fixed at color zero, and it changes color across every Hamming-distance-one edge in the induced cube on S. If the induced cube is connected, its rooted bipartite coloring is unique, forcing a repeated form. The d-cube is d-vertex-connected: induct on the two coordinate halves, keeping a cross edge if both halves lose fewer than d−1 vertices; if one loses d−1, the other is intact and each survivor has its cross edge. Therefore |S|>2^d−d forces connectedness and excludes d+2.

## Construction for the lower portion of a dyadic group

Choose the address set S of size n+1 to contain zero and otherwise only labels of weight at least two, so zero is an isolated component. The first d reports are its address bits. Let s be the reported syndrome. If s has weight ≥2, zero is already impossible.

If s=0, query the two colorings g and g+f where g is the ordinary label parity and f is the indicator of any nonzero connected component. Reject iff both replies are 1. Every unit-syndrome tape crosses a retained cube edge, so it gives two 1s if it spent its lie in the opening. Neither coloring duplicates an opening form: |S|>2^(d−1) ensures every direction has some retained edge, and a single coordinate does not change color along the other directions.

If s=e_j, choose a function h on site labels (zero on the dummy) that is constant on every retained edge of direction j and is outside the span of the first d forms. Ask h+address_j and h+address_j+ℓ, where ℓ is the sum of all other address bits. These are fresh and distinct. A tape of true syndrome e_j gives two 1s and has at most one lie remaining. A tape of syndrome e_j+e_i (i≠j) has used its lie and gives different replies. A true zero has also used its lie and gives two 0s. Accept exactly on 00.

To see that h exists, constancy on these disjoint direction-j edges gives a subspace of dimension n−E_j. Its intersection with the address-form span has dimension d−1, as at least one such edge exists. For d≥4, n−E_j≥floor(n/2)≥2^(d−2)≥d. The only d=3 case in this construction is n=4; S={0,3,5,6,7} has one edge per direction, so n−E_j=3.

## Upper portion: three extra queries

Take arbitrary distinct nonzero addresses and ask the d bits plus their total parity. If the opening word has even weight, it is clean; if its weight exceeds one and is odd, zero is impossible. If exactly one bit is 1, the lie was spent and repeating that bit would distinguish zero from all rivals. Instead ask any form h outside the opening span and h plus the indicated form, and XOR their replies. They are fresh, since n>d in this upper portion for n≥3. This costs d+3. For n≤2 there are only n-dimensional parity forms and not enough distinct reports to correct one lie, as even a clean zero certificate needs d bits and robust depth is at least d+2.

This exact adaptive penalty is caused by saturation of the cube of address labels, not by any evidence about parity sparsity on actual prime tapes.
