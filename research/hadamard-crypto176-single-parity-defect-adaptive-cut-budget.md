# A sharp adaptive cut budget for one parity defect on a complete graph

2026-12-23. Rotation 176: pure finite graph combinatorics inspired by the single movable parity violation in the proof-complexity overview. No lifting, proof-system lower bound, or cryptographic construction is used.

Fix a connected simple graph G with edge bits x and vertex parity charges b of odd total. Promise that precisely one vertex violates its charge. One may read named physical edges once and must identify the defective vertex for every promised input.

## Exact information in partial reads
For the set S of read edges, let G-S have components C. A transcript determines the corrected charge b'_v by subtracting the sum of read incident bits. A component C has a completion iff its total corrected charge is zero except for the component containing the defect, where the total is one. This follows from the incidence map over F2 of a connected graph having image exactly the even-sum vectors (route parity along a spanning tree). Thus a consistent transcript specifies exactly one candidate component, and every vertex in it remains possible. For a fixed defective vertex, all possible transcripts have the same number of preimages, 2^(|E-S|-|V|+c(G-S)). No statistical information inside the component is available with uniform edge completions.

Fixed-bank exact localization on K_n requires reading every edge: any unread edge leaves its endpoints indistinguishable in an allowed transcript. More generally on arbitrary G the same conclusion holds. Adaptivity changes this sharply.

## The complete-graph optimum
Let F(1)=0, and for n>=2 define
F(n)=floor(n/2)ceil(n/2)+F(ceil(n/2)).
The minimax adaptive read budget on K_n is exactly F(n). Thus at n=2^h it is (n²-1)/3 rather than n(n-1)/2. At arbitrary n it is n²/3+O(n), by unrolling along n_i=ceil(n/2^i).

To prove the dynamic program, consider the first read that disconnects the unread candidate component. Until that occurs, all vertices remain possible, by the exact partial-read lemma. Removing one edge can split it into precisely two components, with sizes a,b. Every one of the ab edges across that cut must already have been read. An adversary may select either side: the final read's bit can place the defect on that side, and preceding internal reads imposed no condition distinguishing its vertices. Account for all already-read edges inside the chosen component as credits: the future cost plus those internal reads is at least the optimal cost starting from a complete graph on that side. Indeed the algorithm together with the credited partial transcript extends to a full adaptive decision tree there; until a disconnect, any specified consistent transcript is possible and the remaining candidate component is the only information about the fault. More directly, recursively charge disjoint sets of read cross-edges along the actual nested component path. Each split charges a*b, and the adversary chooses the branch with larger lower bound, independently of pre-read edges. The upper bound reads every cross-edge of the chosen split then recurses in the defective side. Thus the optimum obeys f(n)=min_{a+b=n,a,b>=1} (ab+max(f(a),f(b))).

Balanced splits attain the minimum at every n. The following proof also establishes monotonicity of F. Its increments are
F(2m+1)-F(2m)=m+F(m+1)-F(m),
F(2m+2)-F(2m+1)=m+1.
These are nonnegative by induction. For a<=b prove ab+F(b)>=F(a+b) by induction in a+b, allowing a=0 as equality. Expand F by parity, then apply the induction to the indicated smaller split:
- a=2x,b=2y: smaller split (x,y), excess >= x(y-x).
- a=2x+1,b=2y+1: split (x,y+1), excess >= (x+1)(y-x).
- a=2x,b=2y+1: split (x,y+1), excess >= x(y-x).
- a=2x+1,b=2y: split (x+1,y), excess >= x(y-x-1).
All are nonnegative. The only cases not reducing have n<=2, immediate. The balanced split gives equality by definition, proving the closed recursion. For powers of two, geometric series gives the exact formula above. For arbitrary n, each n_i differs from n/2^i by less than one; summing the error in floor(n_i/2)ceil(n_i/2) is O(n+log n).

Checks: dynamic programming through n=5000 over all 6,250,000 splits; balanced always attains minimum. Initial costs at n=1..16: 0,1,3,5,9,12,17,21,29,34,42,48,59,66,77,85.

## Dictionary
- Complete-graph parity width and depth: https://github.com/eliottcassidy2000/math/commit/86134351b2267b15f5daeb1b9a49f3046d7dda89 . There balanced three-way merges optimize peak width; here two-way splits optimize total named reads.
- Shannon's nonabelian cut gluing: https://github.com/eliottcassidy2000/math/commit/c8296342ebb074afd9c1fef8434cb2233db56d6f . Here the candidate component is the exact surviving register, not merely the number of connected components.
- Overlapping permutation ports: https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268 . Cut capacity used to move tokens there; the cost here measures the complete crossed rectangle, making a square binary matrix recursively equivalent to a marked tournament seam.
- Cauchy's cyclic 3-color obstruction: https://github.com/eliottcassidy2000/math/commit/a78ffa54ce679534c97fc060de0e7eec57c59de4 . A local cocycle defect can be relocated within a component until a cut is completely resolved.

The result is a finite marked single-defect toy model, not a proof of Collatz, Gilbreath, or a complexity lower bound on general proof systems.
