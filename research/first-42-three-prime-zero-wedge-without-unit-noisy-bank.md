# Omitting the unit row can buy error correction in a three-prime multiplication wedge

The [proper-row order test](https://github.com/eliottcassidy2000/math/blob/0ce81e1112992e3e5e84453e49932f31c1aee562/research/first-42-multiplication-wedge-sharp-partial-divisor-order.md) still needs every prime threshold on mixed n. The [noisy full-row test](https://github.com/eliottcassidy2000/math/blob/7e26c91a9787bc2964bab7212368b4c1db460d72/research/modular-zero-wedge-minimal-valuation-column-banks.md) is bottlenecked by the unit row. What changes when we delete that row and ask only to identify the remaining row from a noisy transcript?

Let n=pqr for distinct primes. Rows are the six proper nontrivial divisors p,q,r,pq,pr,qr. A column of threshold e answers 1 exactly when e divides the row. Physical columns have addresses in 1,…,⌊n/2⌋, with capacity φ(e)/2 for e>2 and 1 for e=2. Let s₁≤s₂≤s₃ be the three single-prime capacities. The attainable distances are exactly 1≤d≤s₁+s₂. At distance d the minimum fixed bank size is

    3d + max(0,d−2s₁).

Thus n=42 can now tolerate one erasure with **six** columns, uniquely one of each threshold type. With the unit row even one erasure is impossible. For n=70 the change is stronger: the six remaining row types can tolerate one wrong bit with **ten** columns, whereas the unit row and the 2-row differed in just one physical column.

## Reduction to six inequalities

Write a,b,c for the counts of single-prime columns and x,y,z for the corresponding pair counts (pq,pr,qr). Distinct singleton rows force a+b, a+c, b+c≥d. A singleton factor and a containing pair differ on precisely the other prime and the pair threshold, forcing

    x ≥ max(0,d−min(a,b)),
    y ≥ max(0,d−min(a,c)),
    z ≥ max(0,d−min(b,c)).

These conditions suffice. Two pair rows differ in two singleton coordinates, already sufficient; a singleton and a disjoint pair differ in all three. Constants can be discarded and counts above d can be capped without losing distance. Sort the chosen counts as a'≤b'≤c'. The total size is then at least 3d+c'−a'. Because a'≤s₁ and a'+c'≥d, the excess is at least max(0,d−2s₁). Feasibility requires d≤s₁+s₂ from the two physically smallest singleton types. Every two-prime threshold has capacity at least the larger of the capacities of its factors: this follows from multiplicativity of φ, with the p=2 case giving equality at the odd factor.

If d≤2s₁ take all three singleton counts equal to ceil(d/2), and every pair count equal to floor(d/2). If 2s₁<d≤s₁+s₂ take singleton counts s₁,d−s₁,d−s₁ in capacity order and take each pair at its tight lower bound. All capacities fit and the lower bound is met. At n=42,d=2, size six forces equal singleton counts, and equality at anything except 1 would exceed the capacities for columns 2 and 3. All three pair counts are therefore exactly one. Standard distance decoding permits 2t+e<d for t wrong values and e erasures.

This is a Hamming recovery result for the six nontrivial row labels, not reconstruction of the missing unit row, nor a factoring algorithm from a succinct n.
