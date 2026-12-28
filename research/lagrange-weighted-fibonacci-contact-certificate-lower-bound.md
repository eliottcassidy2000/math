# Weighted Fibonacci plateaux require logarithmically many speeds

Let r_i=F_(2i+1), a=r_k, b=r_(k+1), and a≤N<b with k≥1. For a nonempty bank B⊆{1,…,N} put M(B)=max_t min_(v∈B) v||vt||. The [weighted Fibonacci plateau theorem](https://github.com/eliottcassidy2000/each-problem/commit/ba847fb45c4f47468069106fc69e5d65900ba726) gives M([N])=a/b and a sufficient bank of size k+1. Any bank attaining this value has at least **1+ceil(k/2)** speeds. Thus the logarithmic order is necessary even for an arbitrary bank with arbitrary marked contacts, rather than only a subset of the exhibited spine.

## An incompatible set of compulsory contacts

At phase t_i=r_(i−1)/r_i for 1≤i≤k, the only speeds with v||vt_i||≤a/b are multiples of r_i. For i≥2 this follows from the source's full nonmultiple bound at the previous plateau, since t_i>a/b; for i=1, every odd v gives v||v/2||≥1/2 and evens give zero. A bank attaining a/b must therefore include at least one multiple of each r_i in this range.

Use only indices i≥ceil((k+1)/2). No speed ≤N can serve two such contacts. In fact for i<j put s=2i+1, t=2j+1. The Fibonacci gcd identity gives gcd(F_s,F_t)=F_gcd(s,t)≤F_(t−s). By addition,

    lcm(F_s,F_t) ≥ F_s F_t/F_(t−s) ≥ F_s F_(s+1) ≥ F_(2s−1).

The last inequality uses F_(2s−1)=F_s²+F_(s−1)², while F_sF_(s+1)=F_s²+F_sF_(s−1). The choice of i gives 2s−1=4i+1≥2k+3, so the lcm is at least b>N. This forces ceil(k/2) different speeds.

## The extra speed at the optimum

Speed 1 itself is compulsory. In the continued-fraction lower bound at a/b, the two factors v and ||v a/b|| on the convergent interval with left denominator F_j are bounded respectively below by F_j and F_(2k+3−j)/b. Their product is a/b plus F_(j−2)F_(2k+1−j)/b. Equality can occur only at j=2 and j=2k+1 and then requires v=F_j. Thus the only binding speeds below b are 1 and a. The relation a²+1=r_(k−1)b gives a(a/b)=r_(k−1)−1/b; moving a tiny amount left of a/b strictly increases the weighted clearance of a, and every other v>1 is already strictly above a/b at the optimum. By finiteness, without speed 1 that nearby phase beats a/b. Speed 1 cannot satisfy any of the previous denominator contacts, so add one to the bound.

This does not identify the exact optimal bank or show that the Fibonacci spine itself is minimum. It proves a factor-two bracket, with no assumption that the bank uses only convergents. The proof uses divisibility solely to compare literal geometric contacts, not an algorithm for factoring or a result on unweighted Lonely Runner.

Archive lenses: [shifted-ruler endpoint compression](https://github.com/eliottcassidy2000/each-problem/commit/9d3d98e685a2e5a601c32030e84f38981b7c0ddb) counts actual endpoint marks rather than all grid sites; [the metagraph completeness order](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611) distinguishes a universal covering budget from one convenient schedule; [literal local skein differences](https://github.com/eliottcassidy2000/math/commit/f885be23e3208889225750f5d63a07d563517f76) exemplify retaining a named local move rather than trusting a global growth extrapolation.
