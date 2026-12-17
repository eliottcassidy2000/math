# Compressing the degree marks of a punctured carousel

[The degree-marked carousel decoder](https://github.com/eliottcassidy2000/math/blob/9c3f5afaac7550cf8acdfda0432b2972b1e52cb3/research/rule90-carousel-intrinsic-port-sharp-arc-edit-distance.md) supplies one outdegree at every vertex. Here all arcs are read once, and additional reports are fixed XORs of the clean binary degree vector. **One total report can be wrong, including a parity report.** The target is the entire original arc carrier; the minimum for recovering only the bypassed cyclic order may differ.

For n=2^m even, the exact minimum number of parity reports is **2m** for m≥2. In particular, width 32 requires and suffices with ten parity marks instead of 32 recorded degrees. For any other n≥4, one can use 2 ceil(log₂ n) parity reports. Width 42 has the proved bracket 10–12. Vertex identities are fixed as places where reports attach; no cyclic registration is assumed.

## A necessary and sufficient Sidon rule

Attach length-r binary labels b_i to the n vertices. The parity report vector is Σ b_i over the high-score vertices. For distance at least three in the combined arc/parity code it is necessary and sufficient that:

1. All pair sums b_i+b_j, i≠j, have Hamming weight at least two.
2. No sum of four *distinct* b_i is zero (the Sidon condition).

Indeed a single differing arc changes degrees only at its two endpoints. Those two labels can be any pair: use a sharp one-arc punctured change and relabel. At arc distance two, degree differences have even support of size at most four. Size zero is impossible because unique odd completions with identical degree marks would still be at distance two. If there are two changed degrees condition 1 already separates the reports; for four use condition 2. Conversely every four labels really can be tested: in the ring of length 2k+1 delete vertex h=2k and move it across vertices 0 and 1 in succession. The corresponding two punctured flips have disjoint endpoint pairs (0,k),(1,k+1). Thus the four changed degree labels can be any four after relabeling. These particular alternatives have the same bypassed order, so the lower bound is deliberately for full repair. The combined distance exactly governs correction of one arbitrary bit.

## A robust construction with 2m parities

In F_(2^m)², use the graph of x↦x³. For fixed s≠0, the sum from x and x+s has second coordinate s x²+s²x+s³. This map has fibers {x,x+s}, since equality reduces to u(u+s)=0. Hence all unordered pair sums are distinct, and no four distinct points sum to zero.

The set of nonzero vectors that are *not* pair sums spans the whole binary space. It contains the entire nonzero vertical axis; above each s≠0, exactly half the vertical values are missing from the pair-sum set. Choose a basis among these missing vectors and make that basis the coordinate unit vectors. Now no pair sum can have weight one and no pair sum is zero. This gives both conditions with 2m reports. Take a subset of the vertices for nonpowers of two; for 42 use m=6.

## Lower bound at powers of two

Let N=2^m with m≥3. The pair count already excludes r≤2m−2. Suppose a Sidon family of N vectors were possible in a vector space of size N²/2 (r=2m−1). Every unordered triple of distinct labels sums to a vector outside the family: otherwise there is a four-point collision. Two triples with the same sum are disjoint, because a shared point would give equal pair sums. Consequently at most floor(N/3) triples sum to any outside vector. The average number per outside vector is C(N,3)/(N²/2−N)=(N−1)/3.

For odd m, N≡2 mod3, and this average exceeds the upper bound. For even m≥4 it attains the bound. Then for every outside y, the triples summing to y partition all but one of the N labels. There are (N−1)/3 such triples, an odd number. The single unused label is therefore y plus the sum of all labels. This injects all outside vectors into the family, impossible since N²/2−N>N. So r≥2m. For N=4 and r=3, the six distinct pair sums would have to avoid zero and all three unit vectors, leaving only four available values; r≥4. At N=42 the same elementary count excludes r≤9.

The marked-carrier proof uses a balanced difference, just as the [Paley shared-edge winding test](https://github.com/eliottcassidy2000/math/blob/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1/research/paley-seven-sparse-physical-edge-sharp-period-noise-banks.md) separates physical edge errors from independent face reports. Here the actual check is a parity of named degrees and its own bit may be faulty. It does not make guarantees about errors correlated across arbitrary recomputed observations.
