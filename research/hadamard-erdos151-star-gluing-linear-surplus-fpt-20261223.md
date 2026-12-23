# Near-conference selector decoding at every fixed linear surplus via star gluing

The [half-surplus cut theorem](hadamard-erdos151-near-conference-half-surplus-local-cut-decoder-20261223.md) used a single global minimum cut. Retain the individual vertex-star partitions instead: most stars have tiny error even if their sum is large. This gives a fixed-parameter algorithm and covers EVERY fixed linear surplus t=O(k), not just t<k/2.

Use the same notation n=4k+1, lambda=k-1, omitted triangles O, |O|=n(n-1)(n-5)/24+t, delta=max(lambda-c_ij)_+, A=max_i sum_j |c_ij-lambda|, and L=2sqrt(2t)+sqrt(n+16t+4A).
Choose an integer tau>=0 and put a=lambda-delta-tau, P=(a+1)(k-sqrt(2t)/2).
Assume a>tau, P>=max(4L^2,4a), and 2k>sqrt(2t). Let B=min(n-1,floor(3t/(tau+1))). If floor(3t/(tau+1))>=n, the starred algorithm below is replaced by exhaustive coloring; the interesting regime is B<n and floor(3t/(tau+1))<n.

**Theorem.** Under these numerical conditions, existence of a triangle selector is decidable in n^{O(1)} 3^B 2^{B(B-1)/2} time (up to a factor B+1), with no known selector or underlying conference graph required. A returned coloring is checked exactly. If t<=Ck for fixed C, A=o(k^2), and delta<=(1-eta)k for fixed eta>0, choose tau=floor((lambda-delta-1)/2). For sufficiently large k this satisfies all the conditions with B=O(C/eta). Thus every fixed linear surplus is polynomial-time decidable, including possibly nonregular selectors. In particular c_ij>=lambda and t<=Ck is included since A<=3t.

## 1. The local marked observation

For a hypothetical actual selector let b be its number of omitted NONmonochromatic triples; the exact budget is b+sum_i e_i^2/2=t. At v write b_v for the number of these triples incident with v. Then sum b_v=3b<=3t, so at most floor(3t/(tau+1)) vertices have b_v>tau. Call those vertices bad. The remaining good vertices require no known identification.

At every good vertex v, its omission link on the other n-1 vertices consists of all true monochromatic triangles through v and at most tau further edges. The true monochromatic part is two neighbor graphs, one for each color of spoke. Each has size at least 2k-sqrt(2t) and minimum degree at least a, since h_vj >= c_vj-b_v >=lambda-delta-tau. Both sizes are positive. For any cut of a single neighbor graph, a smaller shore s<=a costs at least s(a-s+1)>=a. If s>=a+1, the Seidel estimate from the preceding theorem gives at least (s(d-s)-L sqrt(s(d-s)))/2 >= P/4 >=a. So each neighbor graph has every nontrivial cut of cost >=a>tau.

The true two-shore cut of the entire omission link costs at most tau. Every nontrivial minimum cut therefore preserves each true shore, and necessarily equals the actual spoke partition up to complement. Compute one arbitrary minimum cut at every vertex. This is a list of n named binary stars; only B can be wrong. No recovery of the missing triangles is needed.

## 2. A general star gluing lemma (independent of conferences)

Given any allowed triangle palette and candidate binary star at each vertex, suppose some satisfying coloring agrees with all but at most B stars, independently up to reversal. If B<n then it can be found in n^{O(1)} 3^B 2^{binom(B,2)} time. The same procedure rejects if no satisfying coloring exists.

For each possible pivot r, orient every other star via its shared spoke with r. A good pivot exists on any satisfying branch, and then every good star is exactly oriented in the same physical frame (up to one overall reversal). Keep a growing set D of discarded stars, never including r, and a permanently marked color for every edge internal to D. Begin with D empty.
- If the two candidate values for an edge between retained vertices disagree, at least one of these two vertices is bad along a correct branch. Branch by discarding either endpoint other than r.
- Otherwise glue the candidate stars: a pair with a retained endpoint reads that endpoint, and an internal pair reads its marked color. If all allowed triangles are nonmonochromatic we are done. If an allowed triangle is monochromatic, branch by discarding any retained endpoint other than r. Along a correct branch D consists only of bad stars and all internal colors equal the actual solution, so at least one retained endpoint of the violated face is bad.
- When adding a vertex to D, branch over its 2^{|D|} colors to the old D. Never change an existing marked internal color. Stop a branch if more than B discarded stars are required. Every genuinely satisfying coloring has a surviving branch for a good pivot, since all new choices can agree with the same actual coloring.

Each level multiplies the number of branches by at most 3*2^{|D|}; summing the search tree gives the bound. Verification is independent of the promise: even on instances with no good pivot a returned witness must satisfy the actual palette. This replaces a global exponential search in n by a search in the small defect corner only.

Independent finite replay of the star lemma: 800 planted palettes on 5--13 sites, with zero to four independently randomized corrupted stars and arbitrary star reversals, all succeeded (largest tree search 4543 nodes); 30 arbitrary-star banks against the full K6 palette all correctly rejected. This is a check of the generic gluing procedure, not the proof of the spectral inequalities.

## 3. Why this is a general change of perspective

Previous graph cut gave a unique global selector at t<k/2. Now uniqueness is unnecessary. The average number of defects per vertex, not the worst global accumulated defect, forces exact local readings on most sites. The remainder is a small named induced pair matrix, with binom(B,2) bits, rather than independent corrections to all nB incidences.

- The [two-residual block removal](hadamard-erdos151-two-residual-six-set-gluing-20261223.md) and the three-residual dumbbell frontier similarly leave only internal pair ambiguity after external marks are frozen.
- The [64-tiling Sudoku shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md) supplies the marked seam perspective: the quotient is read on common spokes, not by independent relabelings.
- The [27/125 affine lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md) motivates keeping the cubic global structure and a low-dimensional defect register separately.
- Shannon's nonuniform collinear-omission classification is a different local partition forcing theorem. Here the partitions come from a quantitative approximation to the extremal triangle count. Both use named cross-shore stars.

No unrestricted Erdős 151 proof is claimed. The numerical promises above are measured on input omissions alone, and the algorithm works without assuming a solution exists.
