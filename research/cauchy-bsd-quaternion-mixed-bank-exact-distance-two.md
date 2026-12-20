# Every rectangular mixed triangle bank has an optimal distance-two construction

For root and leaf shores of sizes 2≤k≤m, the minimum number of *distinct mixed triangle queries* giving switching-class Hamming distance two is
```
2 [ binom(k,2) + binom(m,2) ].
```
Keep the labels of the all-mixed quaternionic determinant construction: selecting fewer of those queries leaves its per-query volume gap unchanged. This is a combinatorial probe result, not a global rank or height claim.

The same-shore lower bound is Euler's: flipping a single edge within a shore changes exactly the measured triangles containing it, so every such edge must occur at least twice. Each mixed triangle contains one same-shore edge. The [Harary repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) introduces supplemental queries. The [sharp wide-prime-shore result](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) can already attain this lower bound on its stated prime shores. The construction below covers all shore sizes at distance two, including balanced and nonprime sizes; the proof in this note is specific to d=2. Subsequent paired extensions by [Littlewood](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) attain the degree lower bound for all 2≤d≤min(k,m). Gauss’s common-gauge cut formulation makes the full insertion-block connectivity explicit.

## A balanced induction using the tetrahedral face swap

Work over F₂ with triangle value the sum of its three edge labels. The difference of two tournaments has all triangle values zero exactly when its edges are a vertex cut (a switching). To check distance after adjoining vertices, suppose a difference gives at most one nonzero measured value. Its old values must all vanish by the old distance, so gauge the old edge labels to zero. All new constraints below can then be checked on the prospective new edge labels alone.

Start on a 2×2 split by using all four faces of the tetrahedron. Their sum is zero, and fixing a star gauge makes three values recover the three remaining edges. Each same-shore edge occurs twice.

Suppose the old shores are s×s and add a root u and leaf v. Choose an alternating Hamilton cycle of the complete bipartite graph on the *old* shores (e.g. R_i–L_i–R_(i+1) with cyclic indices). Along each edge xy of that cycle put both tests uxy and vxy. Their values after the old gauge are the consecutive differences of the vectors of spokes from u and v. Initially they would leave uv unread. At one old cycle edge ab, replace uab and vab by uva and uvb. This tetrahedral face swap preserves the exact count of uses of every same-shore edge: the two removed faces and the two added ones each use ua and vb once when a is old root and b old leaf. The other new same-shore edges occur twice by cycle degree.

The XOR of all the new tests is identically zero: each of the original two cycles sums to zero after old edges cancel, and the tetrahedral identity preserves their combined sum. Therefore at most one nonzero implies no nonzero. The undeleted cycle edges form a spanning path, so zero tests on that path force the spokes of u to be constant across old vertices, and likewise the spokes of v. Switch u and v to remove those two constants. Either new joint face then forces uv to vanish. Thus the balanced extension keeps distance at least two while using each new same-shore edge exactly twice.

## Rectangular extension

Once the roots reach k, append new leaves one at a time. On the old shores choose a spanning connected bipartite graph in which every old leaf has degree two and no edge is a bridge. To do this, use an alternating cycle on the roots and any k of the old leaves; connect every other old leaf to the same two distinct roots. Each extra two-edge path lies on a cycle with a path in the original cycle.

For every edge xy of this graph read vxy at the new leaf v. Every new same-shore edge occurs twice (the two neighbors of its old leaf endpoint). After the old gauge, these tests are the cut code of the connected bridgeless graph: a nonconstant spoke vector produces at least two nonzero checks. Zero allows one switch at v to kill all spokes. Hence the enlarged bank still has distance at least two. Flipping a single same-shore edge proves exact distance two for every bank above.

There is also an erasure decoder: recover/gauge the old restriction recursively. At a balanced rung, if a test in the new block was erased use its block XOR to fill it, reconstruct spokes along the spanning paths, and read uv from either joint face. At a rectangular rung, the residual graph remains connected after one deletion and path XOR reconstructs the spokes. These are one-erasure statements, not one-lie correction at distance two.

## Novelty and archive ledger

- [Graceful/square-sum exchanges, October 19](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/graceful_square_exchange_20261019.md): work with a named exchange rather than redraw the whole path. Here deleting one named cycle edge leaves the spanning path and the tetrahedral replacement preserves the same-shore incidence budget.
- [Two-anchor Ferrers chains, December 14](https://github.com/eliottcassidy2000/math/blob/f9a567ac841bcbf0b6902a5b2c890d29a7436ab1/research/gauss_erdos25_two_anchor_ferrers_profile_chains_20261214.md): retain one common reference while comparing fibers. After fixing the common old gauge the remaining measurements are graph cuts, rather than independent votes at roots and leaves. No prime-density argument is transferred.
- [Integral local gluing counterexample, December 14](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md): separate compatible shores can miss a joint mark. The two paths do not see uv until the tetrahedral swap. The current [confluent-jet result](https://github.com/eliottcassidy2000/math/blob/51d9d9b314aec7ab739b1f5abe49bec426c06c0b/research/euclid-bsd-support-collision-and-missing-triple.md#confluent-extension-the-same-identity-for-integral-jets) makes the related observation that full separately read ranks do not control a joint determinant. The mechanism here is binary parity, not a jet valuation transfer.

Exact replay below checks all 99 pairs 2≤k≤12, k≤m≤15 by exact binary row elimination. Full rank gives injection modulo switching; a row in some dependency is not a coloop, so no single erasure loses injection. The elimination residual dependencies form a basis; their union checks all rows.
```js
function build(k,m){
 const out=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
 const R=[0,1],L=[2,3];
 const put=(...v)=>out.push(v.sort((a,b)=>a-b));
 const cycle=()=>L.flatMap((l,i)=>[[R[i],l],[R[(i+1)%R.length],l]]);
 for(let s=2;s<k;s++){
  const u=2*s,v=u+1,E=cycle(),[a,b]=E[0];
  for(const [i,j] of E.slice(1)){put(u,i,j);put(v,i,j);}
  put(u,v,a);put(u,v,b);R.push(u);L.push(v);
 }
 while(L.length<m){
  const v=R.length+L.length;
  for(const [i,j] of L.flatMap((l,h)=>h<k?[[R[h],l],[R[(h+1)%k],l]]:[[R[0],l],[R[1],l]]))put(v,i,j);
  L.push(v);
 }
 return {out,R,L};
}
for(let k=2;k<=12;k++)for(let m=k;m<=15;m++){
 const {out,R,L}=build(k,m),n=k+m,D=(n-1)*(n-2)/2;
 const N=k*(k-1)+m*(m-1);if(out.length!==N||new Set(out.map(x=>x.join())).size!==N)throw Error("count");
 const shore=new Set(R), cnt=new Map;let idx=0;
 const P=Array.from({length:n},()=>[]);for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)P[i][j]=1n<<BigInt(idx++);
 const bit=(a,b)=>P[a][b]||0n;
 let deps=0n,rank=0;const W=[];
 for(let h=0;h<N;h++){const [a,b,c]=out[h];let B=[[a,b],[a,c],[b,c]].filter(([x,y])=>shore.has(x)===shore.has(y));if(B.length!==1)throw Error("mixed");
  const key=B[0].join();cnt.set(key,(cnt.get(key)||0)+1);
  let v=bit(a,b)^bit(a,c)^bit(b,c),s=1n<<BigInt(h);
  while(v){const j=v.toString(2).length-1;if(!W[j]){W[j]=[v,s];rank++;break;}v^=W[j][0];s^=W[j][1];}
  if(!v)deps|=s;
 }
 if(cnt.size!==N/2||[...cnt.values()].some(x=>x!==2)||rank!==D||deps!==(1n<<BigInt(N))-1n)throw Error([k,m,rank,D]);
}
```
