# Five disjoint cut tests settle the length-three subdivision even with square seams

The [projective-cube cut bank](kaczynski_erdos23_disjoint_cut_bank_folded_cube_stability_20261211.md) gave physical subdivisions at lengths ℓ≥11 when h=5. It actually works at **every uniform odd ℓ≥3**. Precisely, take a simple core of odd girth five admitting five colorings with pairwise disjoint paid edge sets (equivalently a homomorphism to the folded four-cube). Then its private uniform odd ℓ-subdivision has sharp weighted bipartization bound B≤W²/(5ℓ)². This also holds for unequal odd lengths ≥ℓ₀≥3 when the physical odd girth is 5ℓ₀. It includes Petersen and the square-containing Clebsch graph. No exact fractional packing hypothesis is needed. It does not cover every triangle-free core with squares.

Normalize Σx_e=1, with x_e the square root of the cheapest product on physical path e, and put s=√B, ε=1−5s. The disjoint tests have total x-weights t_i≥s. Select one largest x-value m_i in each test, so the mass U outside the five selected edges satisfies U≤2ε by the disjoint-bank lemma. If those five edges contain an odd cycle, it is itself a pentagon; adjacent AM–GM on that lifted cycle and pairing the outside private interiors gives W≥ℓ₀−U≥ℓ₀(1−ε)=5ℓ₀√B. It remains to consider a bipartite set of selected edges.

## A bipartite selection cannot be too close to optimum

Let K=(1+√2)/2. When ε≤s, we have t_i≤2s. In each test, with total t∈[s,2s], let Q be the sum of squares of all weights except a largest one. Since the total squared bill in that test is at least s²,
  Q≤K s(t−s).
To see this scale s to one. On 1≤t≤√2 a largest m is at least 1/t≥t/2, since the square sum is at most m t. Write v=t−m≤t/2; then m²+v²≥1 and hence v≤(t−√(2−t²))/2. The largest possible v²/(t−1) on that range increases to K: set t=v+√(1−v²), so the ratio is v/[1−v/(1+√(1−v²))], increasing for 0≤v≤1/√2. On √2≤t≤2, Q≤m(t−m)≤t²/4 and t²/[4(t−1)] is decreasing, with value K at √2. This proves the claimed bound.

The unused edges outside the tests have total mass t_0, so their square sum is at most t_0²≤s t_0 when ε≤s. A coloring of the bipartite selection pays only unselected edges. Thus s²≤K s ε, giving ε≥1/(5K+1). If ε>s this latter lower bound also holds immediately. In all cases a bipartite selection forces ε≥1/(5K+1)>0.14.

## Charge five distinct hubs

Any simple bipartite graph with at most five edges is a pseudoforest: components on at most four vertices have no more edges than vertices, and a component on five or more vertices has at most five edges in total. Its edges can therefore be assigned distinct incident vertices (orient a tree towards or away from a designated root as appropriate; orient the unique cycle cyclically and the attached trees away from it, then assign heads). To the five selected paths charge one assigned hub apiece together with all their private interiors. These charged sets are disjoint.

An odd path of ℓ_e vertices with adjacent products at least x_e² has vertex mass at least sqrt(ℓ_e²−1) x_e. For completeness scale x_e to one and write its 2m+1 masses as m+1 odd-position masses y_0,…,y_m and m intervening ones. The i-th intervening mass is ≥max(1/y_(i−1),1/y_i). Use relative coefficient (m+1−i)/(m+1) on its left inverse. Summing these convex lower bounds assigns coefficient m/(m+1) to each odd inverse. If their masses total A, the intervening positions thus total at least m(m+1)/A by Cauchy. Minimize A+m(m+1)/A. This proves the bound.

Apply it to each selected physical path with its assigned hub (exclude its other hub). Charge only interiors on every other path. With δ=ℓ₀−sqrt(ℓ₀²−1)≤3−√8, this yields
  W≥(ℓ₀−δ)(1−U)+(ℓ₀−1)U≥ℓ₀−δ−2(1−δ)ε.
Since ε≥1/(5K+1)>δ/(1+2δ) and ℓ₀≥3, the last expression exceeds or equals ℓ₀(1−ε). That completes the proof. A balanced lifted shortest pentagon gives equality. The bipartite branch is strict, so in positive equality U=0 and the adjacent AM–GM equality on the selected pentagon forces equal weights and zero mass elsewhere.
