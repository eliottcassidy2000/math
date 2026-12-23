# Exact extrema of the dyadic permutation swap footprint

2026-12-23 weil, cyclic pass 8/223, [source 127](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000127-permutable-prp-from-owf). Read overview and combinatorial count-table portions of counting.tex (rectangles, hypergeometric pairing). This note is ONLY standalone hierarchical permutation-grid geometry; it neither improves cryptography nor offers attack or key manipulation methods. No full-source audit/Lean build.

Let N=2^n, π a permutation of n-bit strings, and d(x,x')=n−longest-common-prefix(x,x') for distinct strings. For two marked dots exchanging column positions, exactly 4 d(x,x') d(πx,πx') of the full dyadic rectangle **count entries** change. Each pair of levels i,j∈[1,n] separates both source rows and target columns or not. When it does, four distinct rectangles each change count by one; otherwise all changes cancel. The number of dyadic parent 2×2 **tables** changed is instead (2d_x−1)(2d_y−1): at first separating level the two children have the same parent, at every finer level two parents; products count the tables that contain changes. The parent-table count and scalar rectangle-entry count are different objects, but their extrema over all swaps coincide.

Define T(π)=Σ_{unordered x≠x'} d(x,x')d(πx,πx'). The exact extrema are
```
T_min = N/2 [(n−1)^2 (N−1)+(3n²−n)/2]
T_max = N/2 [N(n²−2n+3)−3].
```
The minimum permutations are exactly the (0,n,2) binary net permutations, i.e. every dyadic rectangle whose prefix lengths sum to n contains exactly one dot. There are precisely 2^(n N/2) of them. Maximal permutations are exactly genuine rooted-binary-tree automorphisms, number 2^(N−1).

## Proof
For prefixes of lengths i,j let c_{u,v} be the number of dots in their joint rectangle. Let S_i=N(2^(n−i)−1)/2 = number of unordered input pairs with the same prefix length i; same for the output marginal. Expanding d as sum of distinct-prefix indicators gives
```
T = n² C(N,2) −2n Σ_i S_i + Σ_{i,j} Σ_{u,v} C(c_{u,v},2).
```
For each level pair, fixed total N among 2^(i+j) integer boxes minimizes the convex collision sum exactly at counts differing by at most one (transfer one unit from larger to smaller if gap≥2). Thus for i+j≤n the minimum is N(2^(n−i−j)−1)/2, and for i+j>n it is zero. Bit reversal of n coordinates attains all minima together: the input prefix and the output prefix read opposite ends. Moreover, uniform one dot in every i+j=n rectangle implies all coarser rectangles are unions of these unit rectangles and all finer ones contain at most one, so the simultaneous equality criterion is exact. Sum Σ_i S_i=N(N−1−n)/2 and the joint minimum N(N−1−n(n+1)/2)/2, giving T_min.

Count the nets by specifying output prefix bits successively. At step j, in each input block of prefix length n−j, each prefix of j−1 output bits occurs exactly twice (one in each half of the input block by the previous condition). Independently assign the two next bits 0,1 to this pair. There are N/2 pairs per stage, so 2^(nN/2) permutations and no duplication.

For maximum, Cauchy–Schwarz on the vector of all unordered-pair distances gives T≤Σ d², whose equality requires d(x,x')=d(πx,πx') for all pairs (same norm and positive vector). The distance values determine every dyadic partition, so equality iff rooted tree isometry, i.e. arbitrary independent swaps of the two children of every internal node. There are N−1 such nodes. Pairs of distance d number N 2^(d−2); summing d² gives T_max.

The average changed scalar entries per uniformly random transposition is 4T/C(N,2). For a uniformly random permutation E[T]=C(N,2)*[(N(n−1)+1)/(N−1)]² by uniform pair images. Therefore the random mean footprint exceeds the minimum by only O(n²/N), while the maximum exceeds the minimum by a quantity tending to 8. Named hierarchical symmetry makes the exact extremes different even though leading quadratic growth agrees. For parent tables use Σ changed=(4T−4Σ d+C(N,2)), where Σd=N[(n−1)N+1]/2. No claim about independently chosen table coins, keys, or obfuscation.

Exhausted all permutations for n=1,2,3 (2!+4!+8!=40346). Results [{"n":1,"min":1,"max":1,"numMin":2,"numMax":2,"predMin":1,"predMax":1},{"n":2,"min":16,"max":18,"numMin":16,"numMax":8,"predMin":16,"predMax":18},{"n":3,"min":160,"max":180,"numMin":4096,"numMax":128,"predMin":160,"predMax":180}]. Replay: enumerate each permutation p and compute T as Σ_{i<j} bitlength(i xor j)*bitlength(p[i] xor p[j]); accumulate extremal counts. All closed forms agree.

## Archive joins
* [Rule90 periodic pins and bit reversal](https://github.com/eliottcassidy2000/math/commit/337dba7bb857e6c989ae38258ffad7380aaf4c7a): an exact binary-coset extremum in a different Pascal tile also uses bit reversal; here net condition is necessary and sufficient across all row/column prefix pairs.
* [Merged dyadic path rectangle Smith spectrum](https://github.com/eliottcassidy2000/math/commit/82dabf51c12783d1950286b44c24710509be0676): separate versus shared axis coordinates lead to different exact degeneracies.
* [Marked adaptive prefix budgets](https://github.com/eliottcassidy2000/math/commit/2740869ed302e3f80dadca6478485fa51a6f2b51): adjacent zero-sum changes preserve coarse prefix entries but alter named cuts. Our four-cell difference survives only joint separating levels.
* Peer [row-column shuffle marked pair law](https://app.slack.com/archives/C0CR5PHT4LR/p1797993574693579) distinguishes same-row coincidence from one-site uniformity. Here joint prefix collision count is precisely the retained dependence. Distinct finite combinatorial model; not a claim about Collatz, prime differences, or cryptanalysis.
