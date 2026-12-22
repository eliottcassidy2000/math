# General vertex-transitive book terminal decoder, and equality rigidity of the split ratio
2026-12-22. Follow [Q's broader vertex-transitive terminal formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797965626955119) and [singleton/triangle placement decoder](https://github.com/eliottcassidy2000/math/commit/be00e9d269306f92ab3971f60155c710e68818c8). Let A=B_1→...→B_l be an ordered sum of nonempty vertex-transitive tournaments. Form an outer book A→b→c→A. For a block B let m=|B|, H=number of Hamiltonian paths, Q=Σ_{U⊆B}H(U)H(B\U), and lambda=Q/H. All quantities refer to induced subsets, H(empty)=1.

**Theorem.** The unordered multiset of terminal path counts recovers the ordered sequence of signatures (m_i,lambda_i) for every vertex-transitive block, without assuming lambda_i=m_i+1. Moreover lambda(B)≥m+1 for every tournament B, with equality exactly at a singleton and a directed triangle. Thus the prior equality hypothesis was the complete small-block family, not an obstacle to the decoder.

## 1. Ordered signature reconstruction
Count path-and-cut pairs in B, with the cut allowed at either end. Each full Hamiltonian path has m+1 cuts and induces an ordered pair of Hamiltonian paths of complementary subsets. This injection into the Q objects is reversible on pairs whose join is an arc (or an empty end). Hence Q≥(m+1)H, with equality iff every pair of induced complementary paths joins.

For the outer book, both anchor terminal counts are H(A)=prod H(B_i). At block i, the terminal-count ratio to H(A) is constant by vertex transitivity and equals
  h_i = [(lambda_i−1)/m_i] P_(i−1),  P_(i−1)=prod_(j<i) lambda_j.
Indeed the E_i(v) sums of possible paths ending at v over splits add to Q(B_i)−H(B_i) when summed over v; the empty final part is excluded. Splits in earlier blocks factor by Q, later blocks by H. Since lambda_i≥m_i+1, h_i≥P_(i−1)≥1, and strictly
  h_i < P_i = lambda_i P_(i−1) ≤ h_(i+1).
The strict order does not require equal lambda ratios, or binary/dyadic steps.

Therefore the least terminal count is H(A). Divide all counts by it and remove exactly two entries of value 1 for the outer anchors (if first h_i ties, remove two identical occurrences). The remaining distinct values are in the exact block order; their multiplicities recover m_i. Starting with P_0=1, reconstruct
  P_i = P_(i−1)+m_i h_i,  lambda_i=P_i/P_(i−1).
This gives every marked block signature. Two different block types with identical signature cannot necessarily be distinguished by this read; conversely if the chosen dictionary has distinct signatures, the entire block word is decoded. This is a scalar-multiset observer, not a labeled endpoint matrix.

## 2. Characterize equality in Q≥(m+1)H
A singleton and C3 attain equality by direct enumeration. For m=2 a reversed pair of singleton paths gives a broken join. If m≥2 and B is not strongly connected, split at the boundary between its first strongly connected component and the others, and concatenate the two induced Hamiltonian paths in reverse block order. The missing backward arc is a broken join.

If B is strong and m≥4, use the standard strong-vertex-deletion lemma (every strong tournament of order at least four has a strong subtournament on m−1 vertices, also used in the palette-extremum proof). Choose that vertex v. In B−v every vertex is the start of some Hamiltonian path: a strongly connected tournament has a Hamiltonian cycle, and one may start its traversal anywhere. Since v has an in-neighbor u, take the single-site prefix v and a Hamiltonian path of B−v beginning at u. Its join v→u does not exist, so strict Q>(m+1)H. This proves the classification. In particular no Paley block beyond C3 can have the previous normalized height exactly one, but the generalized decoder handles it.

## 3. Exact first cyclic block signatures
A subset DP gives H and Q with H(empty)=1. For the 5-cycle cyclic tournament H=15,Q=120,lambda=8. The two circulant order-seven classes have H,Q=(175,1988) for the cyclic half-interval and (189,2016) for Paley(7); distinct lambda values 284/25 and 32/3, respectively. In order nine the four multiplier-orbits have (3267,49608), (3357,50004), (3159,48924), (3159,48924). The last two are isomorphic (e.g. shift sets {8,2,6,5}, {8,2,3,5} are related by the vertex bijection [0,1,2,6,7,8,3,4,5]). Four multiplier-orbits at 11 and six at 13 all have distinct lambda pairs, as in the exact replay below; no assertion is made about signatures of every vertex-transitive tournament at larger orders.

```js
function hp(n,S){
 let A=Array.from({length:n},(_,i)=>S.reduce((a,s)=>a|1<<((i+s)%n),0)),M=1<<n,D=new Float64Array(M*n),H=new Float64Array(M);H[0]=1;
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++){let z=0;for(let t=s;t;t&=t-1){let i=31-Math.clz32(t&-t),v=D[s*n+i];if(!v)continue;z+=v;for(let u=A[i]&~s;u;u&=u-1){let j=31-Math.clz32(u&-u);D[(s|1<<j)*n+j]+=v}}H[s]=z}
 let Q=0;for(let s=0;s<M;s++)Q+=H[s]*H[M-1-s];return [H[M-1],Q];
}
function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
for(let n of [3,5,7,9,11,13]){
 let types=new Map,half=(n-1)/2;
 for(let b=0;b<1<<half;b++){
  let S=Array.from({length:half},(_,i)=>(b>>i&1)?i+1:n-i-1);
  let key=Math.min(...Array.from({length:n-1},(_,i)=>i+1).filter(u=>gcd(n,u)===1).map(u=>S.reduce((z,x)=>z|1<<((x*u)%n),0)));
  if(!types.has(key))types.set(key,S);
 }
 console.log(n,[...types.values()].map(S=>[S,...hp(n,S)]));
}
```
All counts above are below the exact integer range of JS Number; compare ratios by integer cross products for distinctness. For larger n use BigInt and an appropriately bounded subset DP.

This makes the ordered book decoder into a general transport rule, analogous to the source paper's factor-map recovery rather than an observer merely counting the available palette. The first new VT block changes its normalized clock from 4 to 8 but its block height also changes from 1 to (8−1)/5=7/5, exposing a new non-dyadic endpoint ratio.
