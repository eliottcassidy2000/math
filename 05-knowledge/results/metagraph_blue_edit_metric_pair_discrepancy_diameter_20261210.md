# The merged blue metagraph is an edit quotient, with a sharp diameter scale

Let $G_n$ be the merged blue metagraph: vertices are $n$-vertex tournaments up to relabeling and converse, and two distinct vertices are adjacent if a single arc can be reversed while preserving a chosen Hamilton path (one bit of the Hamilton-path tiling). Its unweighted graph metric is exactly the ordinary arc edit distance minimized over relabeling and converse. In particular, writing $M=\binom n2$,
$$
 \operatorname{diam}G_n=M/2-\Theta(n^{3/2}).
$$
For two uniformly chosen merged classes the distance is instead $M/2-\Theta(n^{3/2}\sqrt{\log n})$ with probability tending to one. The diameter scale is a metagraph consequence of [Yang–Zeng's tournament intersection discrepancy theorem](https://arxiv.org/abs/2608.27965) and the classical transitive result; the typical scale transfers [Bollobás–Scott](https://people.maths.ox.ac.uk/scott/Papers/intrand.pdf). Below is a short constructive proof of the unsigned bound used by the merged graph and the missing adjacency identification.

The distinction matters for the [March waggly archive](https://github.com/eliottcassidy2000/math/commit/ad83c4ccc67e4d30f092ff914b6e0c42c464c193). A path of blue edges may use a different Hamilton witness at every edge. Its endpoint edit distance need not be measured in the same persistent backbone. The argument below does not identify the minimum **same-backbone** tiling distance with the graph metric in general. Also, [the feedback-arc archive](https://github.com/eliottcassidy2000/math/commit/b8f60850aee16c5a4df093b9fcee211e790e7fd0) determines the transitive vertex's eccentricity, not by itself that all diametral pairs have a transitive endpoint. The order of growth is already quadratic for typical pairs, contrary to the old linear extrapolation.

## 1. Every effective single arc flip is a blue edge

The strong components of a tournament form an ordinal chain with every arc forward between blocks. Each nonsingleton block has a directed Hamilton cycle (Camion's theorem): a longest cycle absorbs any outside vertex with both directions to the cycle by inserting it. Remaining outside vertices either all dominate or all lose to the cycle; if both kinds occur, strong connectivity supplies an arc from a losing vertex to a dominating vertex, and the two can be inserted together. If only one kind occurs, the tournament cannot be strong. Rotating a block's cycle gives a full path with any chosen start or any chosen finish.

Given a single arc $e$, a Hamilton path avoiding it exists unless it is the seam between two adjacent singleton components. If $e$ is within a strong block, cut a Hamilton cycle to avoid it when necessary, and extend the block path through the ordinal chain. If its components are nonconsecutive, a Hamilton path cannot use it. If the components are consecutive but at least one is nonsingleton, choose the path's meeting endpoint in that block to avoid the specified seam. The remaining adjacent-singleton arc is unavoidable, but reversing it just exchanges the two singleton positions and gives an isomorphic tournament.

Therefore a labeled single flip gives either a loop after quotienting or a genuine blue edge. Conversely any blue edge is a single labeled flip. The quotient graph by the isometric action $S_n\times C_2$ on the full orientation cube has distance equal to the minimum Hamming distance between its endpoint orbits: flip mismatches in one optimal alignment for the upper bound, and lift adjacent orbit steps one at a time, relabeling their witnesses onto the current representative for the lower bound. The lift uses labeled orientation states, not a persistent decorated Hamilton path. Thus with sign matrices $A,B$ the exact metric is
$$
 d_{G_n}([A],[B])=\frac12\left(M-\max_{\pi\in S_n}
                      \left|\sum_{u<v} A_{uv}B_{\pi(u)\pi(v)}\right|\right).
$$
For the transitive vertex this is exactly the minimum feedback arc count. Even the same-backbone distance out of that vertex equals the minimum feedback arc count: a minimum-backward linear ordering of the other tournament has no backwards adjacent edge, because swapping such a pair improves the score, so that order already is its directed Hamilton path.

There is also an exact labeled-lift count. Fix a labeled starting tournament $A$, let $d=d_{G_n}([A],[B])$, and let $m_A([B])$ count the labeled orientations in the merged orbit of $B$ at edit distance $d$ from $A$. The number of labeled one-arc paths above the quotient's shortest paths, starting at that fixed representative, is exactly $d!\,m_A([B])$. For each nearest labeled endpoint, the mismatch set can be flipped in any order. Their projections must all be shortest paths, as a loop or repeat would contradict $d$. Conversely any length-$d$ labeled lift of a quotient geodesic ends at a nearest representative and has to flip each mismatch exactly once. This counts arc lifts, not Hamilton witnesses or distinct projected vertex paths.

## 2. A short unsigned discrepancy certificate from two matchings

Let $m=\lfloor n/2\rfloor$, and split the pair indices into sets $I,J$ of sizes $\lfloor m/2\rfloor,\lceil m/2\rceil$. List the vertices of each tournament in $m$ ordered pairs (and one unused singleton if necessary). A pair of pair-indices gives an alternating square
$$
 \Delta_A(a,b;c,d)=A_{ac}-A_{ad}-A_{bc}+A_{bd}.
$$
On any four distinct vertices at least one of the three pair partitions has a nonzero alternating square: in the order $(12|34),(13|24),(14|23)$ the signed combination first minus second plus third is $-2(A_{23}+A_{34}+A_{42})$, which cannot be zero. So for two independently uniform ordered pair lists, each cross slot $(i,j)\in I\times J$ has probability at least $1/9$ of having both squares nonzero. Fix a pair of lists with at least $|I||J|/9$ such slots.

Start by mapping the lists positionwise, then swap images within each pair according to signs $x_i$ for $i\in I$ and $y_j$ for $j\in J$. The full signed overlap $S(x,y)$ is a quadratic polynomial of these signs. Its mixed coefficient is
$$
 C_{ij}=\Delta_A(i,j)\Delta_B(i,j)/4.
$$
This follows by expanding the four entries of a $2\times2$ block under its row and column swaps. All nonzero $C_{ij}$ have absolute value at least one and all are integers of absolute value at most four. The four evaluations at $(x,y),(-x,y),(x,-y),(-x,-y)$ isolate $x^\top C y$ in their mixed signed average. Thus one of those four overlaps has absolute value at least $|x^\top C y|$.

Choose independent fair $y_j$. For a row sum $Z_i=\sum_j C_{ij}y_j$, its variance is $V_i=\sum_j C_{ij}^2$ and its fourth moment at most $3V_i^2$. Hölder gives $E|Z_i|\ge\sqrt{V_i/3}$. For each $y$ choose $x_i$ according to the sign of the row sum. If row $i$ has $n_i$ nonzero entries, $\sqrt{V_i}\ge\sqrt{n_i}\ge n_i/\sqrt{|J|}$. It follows that some overlap has absolute value at least
$$
                 \frac{|I|\sqrt{|J|}}{9\sqrt3}.
$$
This proves an explicit diameter upper bound by the metric identity. It is a self-contained unsigned argument, not a claim of the stronger signed product theorem of Yang–Zeng.

This proof can also find an alignment in deterministic polynomial time, without solving minimum edit distance. Choose the two pair lists using conditional expectations of the number of good squares; for each summand at most four positions in either list are involved, so its conditioned probability is computable by polynomial-size enumeration. Then choose the $y_j$ by conditional expectations of $\sum_i|Z_i|$: the remaining row-sum distributions are bounded-integer random walks with range $O(n)$ and have an exact polynomial-time dynamic program. Choose $x$ from row signs and test the four evaluations. The resulting Hamming path, projected to the quotient, certifies the corresponding upper bound on distance.

## 3. Matching diameter order, and the uniform A000568 model

For the diameter lower bound take a transitive endpoint and use [Spencer's transitive discrepancy estimate, as cited in Bollobás–Scott](https://people.maths.ox.ac.uk/scott/Papers/intrand.pdf#page=2): some tournaments have discrepancy $O(n^{3/2})$ against a transitive one. An elementary alternative is to start with a random tournament. Uniformly for disjoint sets of total size $s$, Hoeffding and a union bound over at most $(2en/s)^s$ such ordered cut pairs bound their signed cut imbalance by $O(s^{3/2}\sqrt{\log(en/s)})$ with positive probability. Split any linear order into balanced dyadic intervals and sum the cut at every branching. The total over level $j$ is $O(n^{3/2}2^{-j/2}\sqrt{1+j})$, so every order has imbalance $O(n^{3/2})$. This gives the lower bound by the transitive metric identity.

The [Bollobás–Scott independent random pair theorem](https://people.maths.ox.ac.uk/scott/Papers/intrand.pdf#page=8) gives both positive and negative discrepancy of order $n^{3/2}\sqrt{\log n}$ with high probability in the labeled model. This transfers to uniform merged classes, not merely classes sampled with labeled multiplicity. Here is the counting check. A permutation moving $k$ vertices fixes at most $\binom{n-k}{2}+\lfloor k/2\rfloor$ unordered pairs. Its other pair-orbits have size at least two, so its number of fixed orientations is at most $2^{M-k(n-2)/4}$. Summing over at most $n^k$ permutations shows that the nonidentity total is $o(2^M)$. A permutation followed by converse can fix an orientation only if every pair-orbit permits it; any singleton unordered pair fixed by the permutation can in principle have its two endpoints exchanged, but there are at most $n/2$ such pair orbits. Every other singleton pair retains the endpoints and makes fixation impossible. Thus whenever fixation is possible, there are at most $M/2+n/4$ pair orbits, and all these group elements together fix $o(2^M)$ orientations. By Burnside, nonfree orbits are a vanishing fraction of orbits and of labeled inputs. Uniform labeled inputs on free orbits push to uniform orbits exactly. The same argument without converse gives the comparison for the ordinary unlabeled [A000568](https://oeis.org/A000568) classes.

Consequently the typical graph distance lies below the diameter by a factor-scale $\Theta(n^{3/2}\sqrt{\log n})$ in the additive deficit, while both have leading term $n(n-1)/4$. In particular a fixed number of waggly flips cannot fill most pairs, even if one allows changing the Hamilton backbone.

## Replay and scope

An independent exact quotient BFS and multi-source orientation-cube distance replay on the Hamilton tilings at $n=5,6,7$ gave graph diameters $(3,4,7)$ on $(10,34,272)$ merged classes. All pairs at those orders also agreed with direct same-backbone distances. That finite comparison neither identifies the two definitions at general order nor constrains the separately weighted blue walk.

```js
function run(n){
 const ed=Array.from({length:n},()=>Array(n).fill(-1)), e=[];
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){ed[i][j]=e.length;e.push([i,j])}
 const d=e.length,N=1<<d, cls=new Uint32Array(N), members=[], keys=new Map();
 const G=new Uint8Array(n*n);
 function canon(scores,op){
  const groups=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)groups[op?n-1-scores[i]:scores[i]].push(i);
  const L=groups.flat(), ends=[];for(const group of groups)for(const _ of group)ends.push(ends.length+(group.length-group.indexOf(_)));
  let best=2**(n*(n-1)/2);
  function rec(k){if(k===n){let x=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)x=2*x+(G[n*L[i]+L[j]]^op);if(x<best)best=x;return}
    const lim=ends[k];for(let v=k;v<lim;v++){[L[v],L[k]]=[L[k],L[v]];rec(k+1);[L[v],L[k]]=[L[k],L[v]]}
  }
  rec(0);return best;
 }
 for(let m=0;m<N;m++){
  const s=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const b=j===i+1?1:m>>ed[i][j]&1;G[n*i+j]=b;G[n*j+i]=1-b;s[i]+=b;s[j]+=1-b;}
  const key=Math.min(canon(s,0),canon(s,1));if(!keys.has(key)){keys.set(key,members.length);members.push([])}let c=keys.get(key);cls[m]=c;members[c].push(m);
 }
 const M=members.length,adj=Array.from({length:M},()=>new Set());
 for(let m=0;m<N;m++)for(let l=0;l<d;l++)adj[cls[m]].add(cls[m^(1<<l)]);
 const F=new Int8Array(N),Q=new Int32Array(N),R=new Int16Array(M),S=new Int8Array(M),deg=new Int8Array(M);
 let bad=0,dia=0,dib=0,watch=[];
 for(let c=0;c<M;c++){
   let q=0,end=0;F.fill(-1);for(const s of members[c]){Q[end++]=s;F[s]=0}
   S.fill(-1);S[c]=0;
   while(q<end){let u=Q[q++],v=F[u]+1;for(let l=0;l<d;l++){let z=u^(1<<l);if(F[z]<0){F[z]=v;Q[end++]=z;if(S[cls[z]]<0)S[cls[z]]=v}}}
   q=0;end=1;R[0]=c;deg.fill(-1);deg[c]=0;
   while(q<end){let u=R[q++],v=deg[u]+1;for(const z of adj[u])if(deg[z]<0){deg[z]=v;R[end++]=z}}
   for(let h=c+1;h<M;h++){dia=Math.max(dia,deg[h]);dib=Math.max(dib,S[h]);if(deg[h]!==S[h]){bad++;if(watch.length<4)watch.push({x:members[c][0],y:members[h][0],graph:deg[h],backbone:S[h]})}}
 }
 return {n,M,dia,dib,bad,watch}
}
console.log([run(5),run(6),run(7)]);
```
