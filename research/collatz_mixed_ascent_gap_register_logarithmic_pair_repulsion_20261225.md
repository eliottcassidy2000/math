# Logarithmic local pair repulsion in sparse mixed-ascent exception banks

2026-12-25. Extends Shannon's [deterministic gap-register and million-gap exclusion](https://github.com/eliottcassidy2000/each-problem/commit/f707fb212dae83af0e6fd76f240bcb3a6396c685), Lagrange's sparse-entry bound, and the [pure-run logarithmic switch fence](https://github.com/eliottcassidy2000/math/commit/e23551b54af1408ebefdc654d23731284e2e267c). This does not assert that all gap registers die or that every positive orbit descends.

In h=(x+5)/2 coordinates a legal rising macro has 8h'=9h+s, s=0 or1. Two rising starts separated by 2z in x (gap z in h) have difference update
8z'=9z+ε, ε∈{−1,0,1}.
For a compatible gap z, its next ε is determined by z mod8: residue 0 means ε=0 (two possible common letters), residues 1 and 7 mean ε=−1 and+1 respectively (one forced opposite-letter pair). Other residues die. A fixed length-k gap register surviving k steps therefore supports exactly 2^Z common start residues modulo8^k, where Z counts zero ε steps (Shannon). The same statement follows by inverting the one-step unit congruence; distinct signed ε words give distinct residue classes for z. No probabilistic independence of orbit states is used.

## 1. Every surviving near-gap loses a logarithmic number of free common letters

Put γ=9/8, η=log γ/log8, σ=log2/log(1+η)>12. For positive z, its legal register remains positive, and z_i+1≤γ^i(z+1). A stretch of r consecutive zero ε's beginning at i makes 8^r divide z_i, so
r≤log_8(z+1)+η i.
Let R be the number of nonzero ε steps in the first k steps. Group the R+1 possible zero stretches with their separators. If u=log_8(z+1), after each stretch plus separator the total processed length satisfies T_new≤(1+η)T_old+u+1. Starting at zero yields
k≤(u+1)((1+η)^(R+1)−1)/η.
Consequently
R≥log(1+η k/(u+1))/log(1+η)−1,
and the number of common start residues is bounded by
**2^(k−R)≤2·2^k(1+η k/(1+log_8(z+1)))^(−σ).**
The z=1 fixed-gap register satisfies this too (every step is nonzero, not free). For a gap that actually dies the count is zero. Unlike the finite million-gap exclusion this applies uniformly to any growing z, albeit weakly when log z is comparable to k.

## 2. Sum all near gaps using an exact weighted prefix

Let 1≤H≤8^k and q=ceil(log_8 H)≤k. For positive gaps z≤H, examine their first q signed ε digits. Each of the 3^q possible gap words determines a distinct residue mod8^q, and the positive gap range fits in one period. Its common-letter multiplicity is 2^(#zero digits); summing these multiplicities over signed words is exactly (2+1+1)^q=4^q. For any surviving prefix z_q+1≤γ^q(H+1), so log_8(z_q+1)≤log_8(H+1)+η q. Apply section 1 for the remaining k−q steps. The total number of ordered (initial common h residue mod8^k, positive gap z≤H) is therefore at most
C·4^q 2^(k−q) · [1+(k−q)/(1+log H)]^(−σ)
≤ C' 2^k H^(1/3) · [1+(k−q)/(1+log H)]^(−σ),
where constants absorb the change of log bases and η. At H=1 there is one positive gap and q=0; the same bound holds.

This is stronger than multiplying the two individual residue counts for subpolynomial H. It uses the exact signed gap prefix support and the actual integer growth constraint to price its tail. It does not assume that any such residue pair is an actual non-descending macro entry.

## 3. Transfer to exceptional contracting-macro starts
For x∈[X,2X] sufficiently large, Lagrange's Matveev height fence implies any non-descending contracting mixed rising/cooling macro must begin with at least k=ceil(log_8 X) rising triples. In h-coordinates that interval has length ≤X/2, so each initial residue mod8^k gives at most one actual x. The number of unordered pairs of exceptional starts in [X,2X] at physical gap ≤2H therefore obeys
**O(X^(1/3) H^(1/3) [1+log(X/H)/(1+log H)]^(−σ)).**
Use q=ceil log_8 H and constant-factor comparisons. For H=(log X)^b with fixed b>0 this gains a factor of order (log X/log log X)^σ over the naive local-count product. For fixed H it is a log-power deficit, in addition to any exact finite danger-gap exclusion. This is a pair-occupation bound, not full unbounded minimum separation: it may still allow individual near pairs, and the need for arbitrarily long surviving difference registers remains open.

A further route is to apply the same zero-stretch budget to higher tuple gap registers; each free common letter requires *all* difference registers simultaneously at zero residue. This should combine the marked tuple counts and the arithmetic time budget, rather than replace them with an independence approximation.

Archive lenses: [unit-difference dominance in odd multiplication tables](https://github.com/eliottcassidy2000/math/commit/5eeb26deae4091f8930d5abb3b8d4686b5da0ee6), [discounted credit versus event counts](https://github.com/eliottcassidy2000/math/commit/a0c55d1298a77b6c9986d97bdaabef0aea0e2e31), [named sparse support and gap observer](https://github.com/eliottcassidy2000/math/commit/a45272910698062272a72da94c9ff8a8a4cd45c5). All bounds concern the specifically mixed-ascent grammar and do not establish the general Collatz conjecture.
