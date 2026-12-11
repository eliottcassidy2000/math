# Transport-compatible cuts: global class-group repairs are sparse, but not cheap by default

Combine [Euler's local transport inequalities](https://app.slack.com/archives/C0CR5PHT4LR/p1796969466997699) with the [global marked/unmarked class-group test](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md). Local minima can fail to share a global frame. There is an exact finite optimization, and **an optimal repair changes the locally cheapest choice at at most D(G)−1 places**, where D(G) is the zero-sum (Davenport) constant of the relevant finite class group. This does not bound the norms of those places.

For each marked prime p of a number field, let H_p be the finite nonempty set of normalized cuts h_1=0≤...≤h_n≤e_p satisfying its indicated local semilinear transport constraints; the inequalities can come from any finite bank of comparisons. A cut h contributes

    τ_p(h)=(h_2[p],...,h_n[p]) ∈ G=(Cl(A))^(n−1)
    w_p(h)=h_n log Norm(p)

for the marked problem. For an unmarked frame use instead G=Cl(A)/nCl(A) and τ_p(h)=(Σ_i h_i)[p]. By the class theorem a global frame exists iff choices have Σ_p τ_p(h)=0. The additive cost Σ_p w_p(h) is exactly log Norm(I_n/I_1), the established archimedean condition-number lower bound. It is a lower bound on actual frame height over general number fields, not an equality there.

## Exact finite optimization and sparsity

A min-plus dynamic program on the finite group G starts at cost zero in state 0 and infinity elsewhere. For each prime and h∈H_p add weight w_p(h) and shift state by τ_p(h); the final cost in state 0 is the least possible depth bill. This handles arbitrary dependence between the possible coordinates at each individual place, without treating their ideal-class contributions as independently selectable.

For sparsity, fix a minimizing local cut h_p^0 of w_p at each prime (break ties arbitrarily). Among all configurations that attain the optimal global cost, choose one differing at the fewest primes from those reference cuts. Let δ_p=τ_p(h_p)−τ_p(h_p^0) at those changed primes. If any nonempty subset of the δ_p sums to zero, reverting exactly that subset preserves the global class and cannot increase cost. Either it improves the optimum, impossible, or it reduces the number of changes. Thus the δ_p form a zero-sum-free sequence in G. By definition of D(G), there are at most D(G)−1 changes; the elementary bound |G|−1 follows by taking prefix sums. If G is trivial no repairs are needed.

## Sharpness and the missing norm control

For a rank-two marked problem over a field with cyclic ideal class group of order d, take d distinct prime ideals of one generator class. One prime may be forced to have h=(0,1), while each of the other d−1 places may choose either (0,0) or (0,1). These local sets occur for e_p=1 by taking an identity comparison at the flexible places and, in a local uniformizer π, using the linear matrix [[0,π^(-1)],[π,0]] at the forced place. Its determinant is a unit; transporting the lattice onto itself requires h_2=1. The reference class is one generator. A global marked frame requires all d−1 flexible changes, so the bound D(G)−1=d−1 is sharp in this class model. The prime ideals can be chosen arbitrarily large in their class ([prime ideal classes via the Hilbert class field](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)), so the norm price can be arbitrarily large even for a fixed number of changed places.

This is a finite certificate for transport and arithmetic gluing, not a construction of an absolute shtuka. It distinguishes three demands on a candidate: local no-negative-cycle feasibility, global class cancellation, and an independent archimedean estimate that actually pays for the repair primes.
