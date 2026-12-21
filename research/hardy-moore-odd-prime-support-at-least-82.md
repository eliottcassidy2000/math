# A second gap in odd Moore support: at least 82 in characteristic five or higher

Assume a degree-57 Moore graph exists, with adjacency matrix A. If p≥5 is prime and (A+8I)x=0 over F_p with x≠0, then |supp(x)|≥82. In characteristic three this argument retains [Lagrange's ≥76 bound and equality diagram](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md), not 82.

Use Lagrange's receipt slots on the support S, |S|=s. Put h=s−58 and K=57−h=115−s. Choose one representative of each coefficient pair {a,−a}; the representatives define one sign shore and their negatives the other. Let k be the size of the smaller shore. Let d(v) be support degree, d₀(v) same-shore support degree, k_v the opposite shore size, t(v) the number of exterior slots with exactly one receipt, and E(v)=Σ_{w∈S∩N(v)}(d(w)−1). Each of the 57 slots receives at least one mark; there are h excess receipts. Each inside slot via w uses exactly d(w)−1 excess, and each nonsingle exterior slot at least one. Thus
     
    t(v) ≥ K−d(v)+E(v).
     
The t(v) exterior singles must be paired with distinct opposite coefficients. These partners are not direct opposite neighbors of v. Therefore d₀(v) ≥ K−k_v+E(v). On the larger shore, if δ is its minimum same-shore degree, its δ same-shore neighbors contribute at least δ(δ−1) to E at a minimum vertex. Hence K−k≤2δ−δ²≤1, implying k≥K−1; also s≥76, as in Lagrange's argument.

## One coefficient pair below 82

Set C=s−k−K≥0 (since s≥76 and the larger shore has at least 38 marks). At any support neighbor w of v, the inequality at w gives d(w)≥d₀(w)≥d(v)−1−C. If d(v)≥C+3 all these neighbors have degree ≥2, making E(v)≥d(v). Otherwise d(v)≤C+2. Both alternatives give
     
    t(v) ≥ K−C−2 = k + 228 − 3s.
     
For 76≤s≤81, this is positive and strictly larger than k/2: indeed k≥114−s, and (114−s)/2+228−3s is at least 3/2 in that range. Pick any two vertices on the larger shore. Their sets of t(v) single-receipt partners in the smaller shore intersect. Any common partner's coefficient is the negative of both their coefficients, so the entire larger shore is constant. Every smaller-shore vertex has at least one single-receipt partner, so it has the opposite coefficient. This is a near-equality rigidity, not just the original equality classification at 76.

## The characteristic-five gap

With all coefficients ±a and p≥5, no exterior vertex can touch exactly three marks: its sum is one of ±a,±3a. Every non-single exterior slot now spends at least *two* excess receipts. Repeat the receipt count, giving
     
    t(v) ≥ 57−d(v)−h/2+E(v)/2,
    d₀(v) ≥ 57−h/2−k_v+E(v)/2.
     
At a minimum same-shore degree δ on the larger shore, 57−h/2−k≤δ−δ(δ−1)/2≤1 for integer δ. The left-hand side is at least 86−s, since k≤s/2. This is impossible at s≤81. The same last argument shows any signed-constant support in characteristic p≥5 has size at least 86. Thus a support of size 82–85, should one exist, must use more than one opposite coefficient pair. No actual graph or extremizing vector is constructed.
