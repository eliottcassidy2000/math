# Sharp guard-token Eulerization of strong tournaments

2026-12-23. Extends [Neményi's literal tournament FRACTRAN compiler](https://github.com/eliottcassidy2000/each-problem/commit/38481a9620d0cb14b6eac3f90803bdbe0e553b4f). It gives the exact worst-case minimum finite guard resource, including the second extremal value. Pure finite combinatorics: not a reduction of general FRACTRAN termination, Collatz or Chan–Pak.

## 1. Statements

For a strong n-vertex tournament T, n>=3, let c(T) be the minimum number of EXTRA arc copies necessary to make the multigraph Euler-balanced with every original arc present. By the last-exit theorem in the peer note that is exactly the minimum extra number of guard tokens for a complete closed execution with an appropriate priority list. The quantity is independent of the flag/guard primes (it does not optimize their integer magnitudes).

Put
    M(n) = n(n²−1)/6 − 2(n−1).

**Theorem.** max c(T)=M(n). For n>=4 the unique extremal isomorphism class is P_n: order the vertices 1,...,n; direct every arc forward except the n−1 CONSECUTIVE arcs i+1→i. For n>=5 the second-largest value over strong tournaments is exactly M(n)−(n−1), attained by a simple doubled endpoint construction. For n=3 there is only the directed triangle; for n=4 only one strong type (the latter also follows from the strong order-four census).

For prescribed distinct starting and finishing flags s,t, let c(T;s,t) be the least extra tokens for a complete open execution from s to t. The maximum over T,s,t is M(n)+n−1. For n>=4 the maximum over T of the CHEAPEST distinct-endpoint open execution min_(s≠t)c(T;s,t) is M(n)−(n−1); the path tournament P_n attains it. In particular the worst closed total token count is binom(n,2)+M(n), cubic, while the same tournament saves n−1 tokens if permitted to choose distinct endpoints. All these optimizations count each extra arc token with unit price.

## 2. Integer potential dual, with a proof

Let b_v=indeg_T(v)−outdeg_T(v). A nonnegative integer vector x_e of extra arcs must satisfy out_x−in_x=b. For an open tour use b+1_s−1_t instead. Strong connectivity ensures an integer solution: route supply units to demand along directed paths. A positive flow can be decomposed into integral such paths and cycles by repeated extraction; discard cycles and shorten paths. Hence all costs are finite. Every feasible integer potential φ with φ_u−φ_v<=1 on every arc u→v gives a lower bound
    sum_e x_e >= sum_v b_v φ_v.
For the open case add φ_s−φ_t to the right side.

There is exact equality for some integer potential, not merely a relaxation. Choose a minimum-cost integer augmentation x. Form the residual graph with every original arc at cost +1 and each reverse arc with x_e>0 at cost −1. It has no negative directed cycle, otherwise augment one unit around a simple negative cycle, decreasing cost without changing imbalances or creating negative copies. Since this graph contains the strong original graph, shortest distances d(v) from any fixed root are finite integers. For every original arc d(v)−d(u)<=1; when used, the reverse also exists, hence d(v)−d(u)=1. Put φ=−d. Then all inequalities hold and all used arcs have φ_u−φ_v=1, so the potential evaluates to the exact minimum. This also proves the integer matching-distance replay below by flow path decomposition.

## 3. Cut compiler and global upper bound

For a feasible φ, translate its minimum to zero. Its distinct levels must be consecutive integers 0,...,k−1: otherwise the cut at a gap of at least two can have NO descending arc (all descending arcs would violate the potential constraint), contradicting strong connectivity.

Let level sizes be n_0,...,n_(k−1)>0. For each boundary between neighboring levels let B_i be the number of descending physical arcs across that cut. Because descending arcs may only connect adjacent levels, B_i>=1 and counts each backward arc once. Let P_i be the total number of vertices below that cut. Since b is the original degree imbalance,
    sum_v b_v φ_v = sum_(u→v)(φ_v−φ_u)
                   = sum_i [P_i(n−P_i)−2 B_i].
In particular this is <= sum_(i<j) n_i n_j(j−i)−2(k−1). This exact ordered-partition potential formula is also a finite selector characterization: any partition with no descending nonadjacent-level arc defines a feasible integer potential, and maximum over all such partitions gives the minimum arc augmentation.

To maximize the upper bound, split any level of size>=2 into two adjacent levels with positive sizes a,b and let L,R be the total sizes strictly below and above the original level. The increment to the distance sum is
    Lb+aR+LR+ab=(L+a)(R+b),
and the cost of one extra boundary is 2. Since L+a and R+b are positive integers summing to n, the net increase is >=n−3. For n>=4 each split is strictly improving. The final all-singleton partition has cuts P_i=i=1,...,n−1, yielding M(n). Strong P_n has precisely one backward arc across each of these cuts and no other backward arc, so its potential φ_i=i achieves equality (shift irrelevant). Explicitly the balanced extra stock on arc i+1→i is i(n−i)−2; every prefix then has equal total incoming/outgoing, which is equivalent to vertex balance. The last-exit criterion selects a successful priority order.

Equality for n>=4 requires all potential levels singleton and exactly one descending arc per cut. The feasibility constraint then forces exactly the orientation of P_n. It is rigid: only one ordered pair has directed distance n−1 (n→1), with the unique descending adjacent shortest path visiting every vertex. All other backward distances are their smaller level differences, all nonadjacent forward distances 1, and all adjacent forward distances at most 2. Thus there are exactly n! labelled maximizers.

## 4. Exact second extremal value

Assume n>=5 and T not isomorphic to P_n. An optimal potential has k<=n−1. If k<=n−2, splitting at least twice loses >=2(n−3)>=n−1 relative to M(n). If k=n−1 there is one level of size 2; if it is interior, then the single splitting increment (L+1)(R+1)−2 is at least 2(n−2)−2>=n−1. If the double level is an endpoint, the splitting increment is n−3. Unless all B_i=1, the additional backward edge loses at least 2, giving a total loss >=n−1. Finally, if every B_i=1 at a double endpoint, the tournament is actually P_n up to labeling: at the lower endpoint, write the two tied vertices u→v; the next singleton's unique descending edge must enter u, else u has no incoming path. Order the tied block v,u, then the remaining singletons in increasing order. This is precisely the consecutive-reversal orientation. Upper endpoint is the converse case. This excludes the only possible smaller loss.

Attainment: double the bottom level, put u→v within it, direct the next singleton w to BOTH u and v, and retain just one descending edge across each subsequent adjacent-level cut. All other edges between levels are ascending. This is strong when n>=5: each vertex can descend to the tied pair, and they reach higher levels by an upward nonadjacent jump. Its potential has gap n−3 for the double endpoint and one extra backward edge costing 2, so evaluates to M(n)−(n−1). It is not P_n because all directed distances are at most n−2: from any upper vertex to the bottom, descend the consecutive singleton levels and then reach either bottom site; from the bottom to w use the next higher singleton then w, from v to u use v→(next above w)→w→u, length 3<=n−2. The remaining singleton pairs have the same distance bounds as a shorter consecutive-reversal chain. The upper bound already proved for nonextremal tournaments now certifies the exact cost. As at the maximum, the potential is an actual certificate, not a heuristic ranking.

## 5. Open endpoints

The potential dual with open b adds φ_s−φ_t, at most k−1<=n−1, so c(T;s,t)<=M(n)+n−1. P_n at s=n,t=1 attains it using the original dual and adding one extra stock unit along each descending arc.

Every choice of distinct endpoints on P_n satisfies c>=M(n)−(n−1) by that same potential. At s=1,t=n subtract one extra stock unit along each descending arc; i(n−i)−2>=1 for n>=4, so original stocks remain positive. This achieves the bound.

For any nonextremal strong T (n>=5) with c(T)>0, remove a single positive extra copy from an optimal closed multigraph. This preserves every original edge and creates exactly the required imbalance for two distinct endpoints (start at the head of the removed copy and finish at its tail); the remaining graph is still strong. An Euler trail and corresponding FRACTRAN priority exist by the last-exit mechanism, so cheapest open cost <=c(T)−1<=M(n)−n. If c(T)=0, add one arc duplicate and a cheapest open execution costs 1, below M(n)−(n−1). Thus the worst cheapest-open graph is exactly P_n. This open conclusion is about allowing the start and final flags to differ, not about a quotient by cyclic shifts of a closed tour.

## 6. Finite independent cost replay

Enumerate all labeled orientations at n=3..6, use Floyd–Warshall for shortest path distances and exact subset DP for matching unit supplies to unit demands. Strong counts 2,24,544,22320; maximum extras 0,4,12,25, attained by respectively 2,24,120,720 labelings. Second distinct maxima at n5,6: 8,20. This matches the all-order proof (not its premise).
```js
function cost(n,mask){let A=Array.from({length:n},()=>Array(n).fill(0)),e=0,b=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,e++){let u=(mask>>e)&1?i:j,v=u===i?j:i;A[u][v]=1;b[u]--;b[v]++}let dist=A.map((row,i)=>row.map((v,j)=>i===j?0:v?1:99));for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)dist[i][j]=Math.min(dist[i][j],dist[i][k]+dist[k][j]);if(dist.some(row=>row.some(x=>x===99)))return null;let source=[],target=[];for(let i=0;i<n;i++)for(let j=0;j<Math.abs(b[i]);j++)(b[i]>0?source:target).push(i);let k=source.length,dp=new Int32Array(1<<k).fill(1000);dp[0]=0;for(let s=0;s<(1<<k)-1;s++){let z=0;for(let w=s;w;w&=w-1)z++;for(let j=0;j<k;j++)if(!(s>>j&1)){let ns=s|(1<<j);dp[ns]=Math.min(dp[ns],dp[s]+dist[source[z]][target[j]])}}return dp[(1<<k)-1]}
for(let n=3;n<=6;n++){let hist={},strong=0;for(let m=0;m<2**(n*(n-1)/2);m++){let v=cost(n,m);if(v===null)continue;strong++;hist[v]=(hist[v]||0)+1}console.log({n,strong,hist})}
```

## 7. Three revived archives and peer bridge

- [November THM-4866 single-cycle floor](https://github.com/eliottcassidy2000/math/commit/3222ec5189c1b418f18067976b1ccbc839dd25df) uses interval chains in which each cut has exactly ONE backward arc, and derives a single Hamiltonian cycle. Our P_n likewise has one backward arc spanning each cut, but its reversed consecutive arcs share endpoints and are NOT the interval-chain family with parts >=2 in that theorem. The cut property transfers to directed Euler augmentation; the Hamilton-cycle conclusion does not. For example P_6 has 17 Hamilton paths versus strong-order-six minimum 15. All Euler cost proofs above are unchanged.
- [July Freiman burden equality core S189](https://github.com/eliottcassidy2000/math/commit/138746e29aea4a4ae65acc72d223be82c6c99d31) derives exact equality of the restricted sumset and extremal min/max chain, with a separately tracked AP step. Our potential-level splitting likewise forces a literal extremal chain; near equality records a double endpoint rather than merely a numerical count.
- [June S537o speed-dipole flow and tension dictionary](https://github.com/eliottcassidy2000/math/commit/5d477d4b16bc6f1967ad3850dba0d2b4b3361010) identifies the modular weighted zero-sum resonance as a nonzero coefficient flow and distinguishes the tension coordinate. Our integer primal shipment and residual shortest-path tension are an exact dual pair; neither the archive's general flow existence claims nor LRC conjectural implications are needed.
- Peer S71's guard compiler and last-exit theorem provide the literal consumer. No assumption that fixed priorities on an arbitrary original graph produce a complete tour; the theorem uses an optimally budgeted multigraph and a chosen arborescent last-exit bank.

Potential next checks: minimize prime-weighted height rather than unit token count, price fixed (not optimized) priority banks, or compare Hamiltonian-path counts and Euler augmentation at near-extremal interval chains.
