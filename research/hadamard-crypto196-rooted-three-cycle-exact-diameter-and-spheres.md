# Exact diameter and sphere polynomial of rooted three-cycle generators

2026-12-23. Rotation 196. Independent finite permutation geometry from the symmetric-group diameter overview, not a worst-generating-set bound.

On A_n, n>=3, use all directed 3-cycles (0 i j) with distinct nonroot i,j. On S_n write tau_i=(0 i) for star transpositions. If g is an even permutation, then the rooted-three-cycle distance equals half its star-transposition distance, exactly.

Let a be the length of the cycle of g containing the root, and let l_1,...,l_c be lengths of the nonroot nontrivial cycles. Put f=#fixed nonroot vertices. Then
ell(g)=a-1+sum_j(l_j+1)=n-1-f+c,
D(g)=ell(g)/2 on A_n.

Proof: multiplying by one star transposition changes ell by exactly ±1. If it joins the root cycle to a fixed point, f decreases1; if it joins a nontrivial outside cycle, c decreases1; if it splits the root cycle, either a singleton is detached (f increases1) or a new nontrivial outside cycle appears (c increases1). Thus ell is a lower bound and a descent procedure: first join every nontrivial outside cycle to the root, decreasing ell each time, then split off fixed points one at a time until identity. This realizes precisely ell star swaps. For even g, ell is even; group a shortest star word into consecutive pairs (they are distinct since equal adjacent swaps would not be shortest). Every pair is one rooted 3-cycle, giving length ell/2. Conversely every rooted 3-cycle is two star swaps, proving equality.

**Diameter is floor(3(n-1)/4).** Write k=n-1. The upper bound follows from c<=(k-f)/2 and even ell. It is attained as follows:
k=4q: root fixed, 2q disjoint transpositions.
k=4q+1: same with one extra fixed point.
k=4q+2: 3-cycle containing root and two other vertices, plus 2q disjoint transpositions.
k=4q+3: root fixed, one outside 3-cycle and 2q transpositions.
Each permutation is even and achieves the claimed distance. In particular the same local marked triangular operation advances a deterministic exact distance ruler, not just uniform reachability.

## All distance spheres in one formula
Let P_n(z)=sum_{g in S_n} z^ell(g). With root fixed as a name, ordinary cycle decomposition gives
P_n(z)/(n-1)! = [x^(n-1)] (1-zx)^(-z-1) exp((1-z²)x).
Proof: the root-cycle factor sum_{a>=1} (zx)^(a-1)=1/(1-zx), choosing and ordering its other vertices. An outside cycle of length1 contributes x; length l>=2 contributes z^(l+1)x^l/l to the exponential formula. Summing gives exp(x+sum_{l>=2}z^(l+1)x^l/l)=exp((1-z²)x)(1-zx)^(-z). This gives the stated formula. The A_n sphere at distance j is coefficient [z^(2j)]P_n(z). Thus even/odd group division is a literal parity projection of the same named root clock.

For uniform A_n and n>=3, the mean distance is exactly
E D = (n+H_n-4+2/n+(-1)^n/(n(n-1)))/2.
In S_n, E f=(n-1)/n and E c=H_n-1-(n-1)/n, giving E ell=n+H_n-4+2/n. Since sign(g)=(-1)^ell, conditioning on even adds E[ell sign(g)] to the mean. Differentiate the coefficient formula at z=-1: the generating derivative is -log(1+x)+2x, giving E[ell sign]=(-1)^n/(n(n-1)) for n>2. Divide by2.

Related walk identity in the group algebra: J=sum_i tau_i, J²-(n-1)I equals the sum of all rooted 3-cycle generators. Thus the nonlazy 3-cycle walk is exactly the two-step star walk conditioning against equal consecutive swaps. This distinguishes the exact distance-half result (no repeats on minimal words) from general two-step spectral mixing.

Exhaustive BFS on A_n n=3..8 (23,115 states), checking every distance against the formula. At n5 distance census 1,12,44,3; n6 1,20,170,169; n7 1,30,460,1689,340; n8 1,42,1015,8379,10408,315. (The five-site three farthest states are exactly the three double-transpositions fixing root.)

## Connections
- Prior two overlapping symmetric groups permutation transport: https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268 — named-port transport has a precise diameter; this new root-triple action has exact all-state rather than just maximum distance.
- Prior positive two-sheet Farey matrix clock: https://github.com/eliottcassidy2000/math/commit/a6d654da9f497c93aa359a443a368fae5737071a — shortest generator sequences price actual transitions, not just finite state count.
- Prior carousel binary orbit threshold: https://github.com/eliottcassidy2000/math/commit/76fbe37dbffc75f8bab0a05602d0c7c9f30f3fa2 — a fixed named root makes internal rotational structure visible.
- Prior three-shore A5/Petersen flag atlas: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/05-knowledge/results/prime_hexagon_petersen_flag_atlas_20261209/README.md — a literal A5 small symmetry dictionary, now with a rooted generator metric.

No general diameter claim for arbitrary generators of A_n or S_n, and no statement about general automorphism towers.
