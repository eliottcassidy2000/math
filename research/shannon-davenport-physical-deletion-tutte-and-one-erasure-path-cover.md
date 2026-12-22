# Saturated arithmetic deletion metagraph: Tutte polynomial and exact one-erasure path-cover law

December 22, 2026. Extend [Neményi's saturated graph XOR compiler](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), [the physical weight dictionary](https://github.com/eliottcassidy2000/math/blob/c1bd6514c6c9ed0f775601ef18b7cffce2409cf8/research/shannon-davenport-graph-weight-counting-hardness-and-karatsuba-low-shells.md) and the team's robust-read compiler discussion. We distinguish physical deletion of arithmetic columns from puncturing observations; the same named zero masks supply a graph model for both.

## 1. Exact deletion–contraction dictionary

Let Q be a simple graph on m labelled vertices, compile R>=1 actual XOR gates per graph edge, starting with four physical positions for each original bit. The sequence is over C4^d, d=m+4R e(Q), length 3d+m and exactly 2^m indexed zero sums, with coordinate forms x_i, x_i+x_j or zero. Form a multigraph H with a distinguished apex 0 and the m original vertices. Each physical coordinate is now an actual edge:
- there are a_i=4+3R deg_Q(i) parallel edges 0–i (form x_i);
- there are b=3R edges i–j for each graph edge of Q (form x_i+x_j);
- there are 3R e(Q) loops at the apex (zero survivor form; not a zero element of the arithmetic group).

Select any physical set D of columns for deletion. A zero sum in the resulting sequence is exactly an old zero sum with every deleted bit zero. Hence each selected edge forces equal vertex bits, with apex bit pinned to zero. Let c(D) be the number of connected components on the ENTIRE m+1 vertex set using only D (including isolated sites). There are exactly
```
2^(c(D)-1)
```
remaining zero sums. This formula is exact for all D, no assumption that they are independent or that the shortened sequence is itself saturated.

A shortened sequence attains the original Davenport-footprint equality 2^(m-|D|) iff |D|=m+1-c(D), i.e. D is a forest (no loops). Each forest-edge deletion contracts the named endpoints; a cycle-closing deletion is a redundant read and loses arithmetic saturation. The remaining survivor code is read on the quotient graph obtained by contracting these components and pinning the apex class. Unanchored contracted vertices have nonzero individual vertex forms left; any original inter-class edge cannot have been selected for deletion (else its classes would coincide). Thus the minimal supports in the shortened code are still exactly connected subsets of the unanchored quotient graph, with the actual multiplicities carried forward. This is a recursive physical metagraph, not a quotient count alone.

The full generating sum over deletion sets by component count and number of physical columns is
```
Z_H(v,q)=sum_(D subset E(H)) v^|D| q^(c(D)-1).
```
It is the normalized Fortuin–Kasteleyn/Tutte random-cluster polynomial. Parallel copies can be grouped only with weight (1+v)^a_i-1 or (1+v)^b-1. Loops contribute (1+v)^(3R e). This gives an exact all-subset deletion spectrum, preserving named physical multiplicities. In particular the least number of columns that eliminates all nonempty zero sums is m, and the number of such minimal banks is the spanning tree count. By the weighted matrix-tree theorem it is
```
det(diag(a_i)+b L_Q) = det(4 I + 3R (2 Deg_Q - Adj_Q)).
```

## 2. Robust bank = edge connectivity

If e flagged deletions of chosen probes are unavailable (equivalently e chosen physical columns fail to be deleted), the remaining probes eliminate all nonzero masks iff their named edges still connect every vertex to 0. Thus a chosen bank tolerates e arbitrary erasures iff its submultigraph has edge connectivity at least e+1. This is also the precise robust marked observation criterion; actual removal of columns is the separate shortening formula above.

The full-bank minimum nonzero support size, equivalently full-bank mincut, is exactly
```
4+6R delta(Q).
```
Indeed any cut separating nonempty U from 0 has W_R(U)=4|U|+6R*incidentEdges(U), at least 4+6R delta; a minimum-degree singleton attains it. Therefore full bank tolerates precisely up to 3+6R delta erasures.

## 3. Exact minimum one-erasure bank: vertex-disjoint path cover

Let pc(Q) be the smallest number of vertex-disjoint ordinary paths covering all m vertices (singletons allowed). Then the exact minimum physical bank tolerating one flagged erasure is
```
B_1 = m + pc(Q).
```

Upper bound. For each path component P, select its consecutive Q edges, one apex edge at each endpoint. It forms a cycle including the apex. For a singleton select two parallel apex edges, always available. The union is connected and has no bridge. Each path on s vertices costs s+1 physical edges, giving the bound.

Lower bound. Any connected spanning multigraph without a bridge has an ear-building procedure starting with a cycle through the apex. If a vertex is missing, choose an edge leaving the current vertex set; it lies on a cycle since it is not a bridge. Follow that cycle from the current set to its first return, giving a path with old endpoints (possibly one endpoint twice) and distinct new internal vertices. Add this ear. Starting cycle with apex removed supplies one path in Q; each subsequent ear supplies one additional path on its new vertices, with no shared vertices. A closed ear and parallel-edge cycle obey the same count. Each cycle-ear consumes one unit of cyclomatic number (edges minus vertices plus one). Further edges not used cannot decrease that number. Thus pc(Q)<=|D|-m, proving the lower bound. This proof does not require the optimal bank itself to be a union of cycles through the apex.

In particular B_1=m+1 iff Q has a Hamiltonian path. For m>=2, at that size any robust set is a spanning cycle (connected, minimum degree>=2, average exactly2). Consequently the precise number of these optimal physical banks is the sum over unordered Hamiltonian paths in Q, with endpoints i,j, of
```
a_i a_j * (3R)^(m-1).
```
A Hamiltonian path in a simple graph has its two traversals identified here. If Q is regular, the endpoint factor is constant; if not, it retains the actual endpoint names. Thus testing whether a one-erasure bank of size m+1 exists is NP-complete in this promised arithmetic compiler class, via ordinary undirected Hamiltonian path; membership uses a physical selected-bank certificate and graph connectivity tests. This is an exact relation to path-cover geometry, not a proof of Chan–Pak's directed tournament range problem.

Small concrete cases:
- Q=K4, R=1: d=28 and physical sequence length88. Minimal zero-erasure banks number 13*25^3=203125. One-erasure minimum size5; there are 12 unordered Hamilton paths and 12*13^2*3^3=54756 optimal banks. Full bank mincut22, hence21 flagged erasures. The 88 and21 here arise from explicit gate and cut counts.
- Q square-sum graph on 1,...,n (edges distinct vertices summing to a square): the exact pc values for n1..24 are
```
1,2,2,3,3,3,3,3,3,3,3,3,3,2,1,1,1,2,2,2,2,2,1,2.
```
So the arithmetic one-erasure threshold distinguishes 15/16/17 and 23 genuinely, not by assigning them special labels. R=1: each n15,16,17 has one unordered Hamilton path with two degree-one endpoints, giving exactly 49*3^(n-1) physical optimal cycles. At n23 the three unordered Hamilton paths have total endpoint weight231, giving 231*3^22 banks. We independently checked all square-sum path supports through24; for n18..22 and24 two complementary path masks exist but no full path. Beyond this finite check the theorem still applies, without presuming eventual square-sum Hamilton existence.

## Exact small replay

All 75 simple graphs on one through four vertices checked against the brute minimum bridgeless spanning submultigraph (the brute uses one copy of each ordinary edge and two apex edges, sufficient for the proved construction):
```js
let total=0;for(let m=1;m<=4;m++){let P=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)P.push([i,j]);for(let z=0;z<1<<P.length;z++){let Q=P.filter((_,i)=>z>>i&1),A=Array(m).fill(0);for(let [i,j]of Q){A[i]|=1<<j;A[j]|=1<<i}
let path=Array(1<<m).fill(false),end=Array(1<<m).fill(0);for(let i=0;i<m;i++)end[1<<i]=1<<i;for(let mask=1;mask<1<<m;mask++){path[mask]=!!end[mask];for(let x=0;x<m;x++)if(end[mask]>>x&1)for(let y=0;y<m;y++)if(!(mask>>y&1)&&(A[x]>>y&1))end[mask|1<<y]|=1<<y}
let F=Array(1<<m).fill(m+1);F[0]=0;for(let mask=1;mask<1<<m;mask++){for(let s=mask;s;s=(s-1)&mask)if(path[s])F[mask]=Math.min(F[mask],1+F[mask^s])}
let E=Q.concat(...Array.from({length:m},(_,i)=>[[m,i],[m,i]])),best=Infinity;for(let mask=0;mask<1<<E.length;mask++){let cnt=0;for(let k=mask;k;k&=k-1)cnt++;if(cnt>=best)continue;let valid=true;for(let S=1;S<1<<m;S++){let d=0;for(let j=0;j<E.length;j++)if(mask>>j&1){let [u,v]=E[j];d+=((S>>u)^(S>>v))&1}if(d<2){valid=false;break}}if(valid)best=cnt}
if(best!==m+F[(1<<m)-1])throw Error([m,z,best,F]);total++}}
console.log(total)
```
Square-sum replay: enumerate all simple path supports by DFS on edges i+j square, then use subset-cover recurrence F(S)=1+min_{P subset S containing lowest bit} F(S minus P). For n18..24 it is enough to test the full path mask and all complementary pairs of path masks. Weighted path counts use the two endpoint degrees and divide directed traversals by two.

## Three archival routes

- [March Tutte metagraph deletion-contraction](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/04-computation/tutte_metagraph_s20co.py): here deletion-contraction is an actual arithmetic survivor-code operation, not simply an analogy to the quotient tournament metagraph.
- [October square-sum path census](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/04-computation/experiments/square_sum_paths_20261014.py): previously a Hamilton existence test; now the same path or a cover of paths governs a sharp fault-tolerant bank in a physically generated extremal subset code.
- [Directed triangle closure reconstructs path covers](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/tournament_triangle_closure_reconstructs_path_covers_20261210.md): path-cover cardinality is again the missing invariant, but this proof applies to undirected graph disagreements and does not assume directed Hamilton path counts transfer.

This supplies an exact arithmetic/graph deletion dictionary and a robust-bank hardness result. No unrestricted conjecture about Hamilton paths or absolute descent is claimed.
