# The five-flag integral obstruction persists at every balanced factor order

Build on [Shannon's four integral bits at five flags](./project-zeros-five-flag-six-view-integral-gluing-four-bits.md). Let n=4a+1≥5, and consider the signed edge vectors of all (n−1)/2-regular factors of K_n, +1 on the factor and −1 off it. (At n=5 these are exactly the pentagonal views, in both orientations.) Let L be the integer kernel of the unsigned incidence map on K_n, and M the span of these balanced sign vectors. Write d=n(n−3)/2. Then

    M = 2L + Z v,    L/M ≅ (Z/2)^(d−1),

where v is any one factor sign vector. In particular n=5,9,13 give 4,26,64 hidden bits, respectively. For higher n these factors are an extension of the marked comparison model, **not** a claim that all factors encode a repair design on n+1 points.

## Integral square-switch basis, not just rational generation

Mark a vertex ∞. Restriction to the edges of K_(n−1) is an isomorphism from L to the lattice of edge weights with total zero: each spoke weight is the negative sum at its finite endpoint, and the marked degree condition then reads minus twice the internal edge total equals zero. An internal edge difference e_ab−e_ac, for adjacent edges ab and ac, lifts to an alternating square on a,b,∞,c. The line graph of K_(n−1) is connected; choose any spanning tree of it. Its signed adjacent differences give an integral basis of the total-zero lattice (leaf elimination proves this exactly).

Every such square switch occurs between genuine regular factors, not just between virtual sign rows. On Z/n take the graph with edges of cyclic distance 1 through a. The edges (0,1),(2a,2a+1) are present, and (0,2a),(1,2a+1) are absent. Switching these preserves every degree. Relabeling the four marked positions realizes each prescribed alternating square. The difference of the two sign vectors is twice its basis vector. Hence 2L⊂M. Conversely every sign vector is all ones mod 2, so every pair difference lies in 2L (the kernel is primitive). Also v is nonzero mod 2, giving the claimed quotient.

One can make a minimal receipt with one actual anchor and d−1 half-differences of actual switch-neighbor banks. Use the line-graph spanning tree above and discard the basis entry incident to any leaf. In the integral basis the coefficient of v on that entry equals ±1, since it is the sole entry nonzero at the leaf coordinate and v has sign ±1 there. Replace this entry by v. This is a unimodular basis change, and no smaller number of integral generators suffices for the quotient. Different half-differences need not use the same physical anchor; retaining that stricter condition is a separate test.

The construction preserves vertex balances like [the K5 complement-tax alternating square](./project-zeros-k5-integral-refinement-complement-tax.md). It uses a named endpoint like the [actual-offset square reader](./chord-layer-square-reader-linear-fault-sharp-replication.md) and orders its integral moves by a tree rather than assuming that coherence of pairwise views clears the cost. It gives no global absolute-shtuka descent.
