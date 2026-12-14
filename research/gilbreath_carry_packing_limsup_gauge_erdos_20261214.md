# Packing reads the upper carry gauge; Hausdorff reads the lower one

**PROVED for supplied fold-difference sets.** Use the notation of [Hadamard's Hausdorff gauge](https://github.com/eliottcassidy2000/math/commit/a700dfb8ab0d96c83394a8f4d6fee93b7e517d07): K is the reflected half-difference set of a mixed base-eight itinerary, r_n=8^(−n), and N_n counts distinct prefix sums. The established probability μ satisfies μ(B(x,r_n)) comparable to 1/N_n uniformly for x∈K, and 1≤N_(n+1)/N_n≤D for an absolute D. No uniqueness of addresses is needed.

For any nondecreasing gauge f tending to zero, put L=limsup N_n f(r_n). Then **the packing measure of K is comparable to L**, with absolute constants including the cases zero and infinity. The packing convention here charges f(diameter) for each disjoint open ball centered on the set. The packing premeasure takes the limit of the maximal total charge as the allowed diameters go to zero; the packing outer measure is the infimum of sums of premeasures over countable covers. [Packing-measure reference](https://perso.lpsm.paris/~tduquesne/Documents/Duquesne_LevyMatter_1_2010.pdf). The proof below does not require f to double.

## Upper and lower bounds

For d∈(r_(n+1),r_n], a centered open ball of diameter d contains a ball of radius r_(n+2) and hence has μ-mass at least c/N_n. Its cost is at most f(r_n). If L is finite, for any H>L and all sufficiently small diameters, each ball has cost at most a fixed multiple of H times its μ-mass. Sum over a disjoint packing and take the limit to get the upper bound, then let H decrease to L.

For the lower bound let A⊂K be any subset, not assumed closed or measurable. Take a maximal r_n-separated set of centers in A. Balls of radius r_n around them cover A, and their masses are at most C/N_n each. There must therefore be at least c μ*(A)N_n centers, where μ* is outer mass. Their open balls of radius r_n/2 are disjoint and cost f(r_n) each. If μ*(A)>0 the packing premeasure of A is at least c μ*(A)L, including infinity. For every countable cover of K, intersect with K and sum: the outer masses must total at least one. Thus the packing *outer measure*, not just the premeasure, has the claimed lower bound. In particular h(r_n)=1/N_n is an exact gauge for both Hausdorff and packing measure.

A local check from the same estimates: at separated scales R≥8r, the largest r-separated subset of K∩B(x,R) has size comparable to h(R)/h(r), uniformly in x∈K. A maximal set covers the inner ball for the lower bound; for the upper bound use disjoint radius-r/2 balls in the enlarged ball and add their masses. The statement includes x near a cylinder overlap.

## The same compact set and gauge can give zero versus infinity

This is not just the possibility of different exponents. Choose n_j increasing so that N_(n_(j+1)−1)/N_(n_j)≥(j+1)^4. Give f the constant value 1/sqrt(N_(n_j) N_(n_(j+1)−1)) at the discrete scales n_j≤n<n_(j+1), interpolating monotonically between scales. Because N_n grows to infinity these choices are possible and f tends to zero. At the beginning of a block N_n f(r_n)≤1/(j+1)^2; at its end it is ≥(j+1)^2. Hadamard's liminf formula gives zero Hausdorff f-measure while the limsup formula gives infinite packing f-measure. The distinction remains available even in a full-dimensional zero-length itinerary. No numerical count of finite prefixes alone without its scale itinerary distinguishes the two readings.

The comparison is for constructed fold words. It is not a realization or packing statement about actual prime triangles.
