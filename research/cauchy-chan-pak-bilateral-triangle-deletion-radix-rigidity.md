# No bilateral windows over singleton–triangle deletion hosts

[Lagrange’s census](https://github.com/eliottcassidy2000/math/blob/bd5387d2471a40a6904708c1436fcdf05c914a9e/research/lagrange-chan-pak-bilateral-no-new-triple-through-nine.md) finds no new three-count seed at orders eight and nine. The following obstruction is all-order and applies to a whole subclass without enumerating hosts or assuming a conserved scalar is a genuine state.

**Theorem.** Suppose the deletion of the marked vertex v has only singleton and directed-triangle strong components. Within this subclass, equality of just (P,W,I,O) in the [bilateral carry](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md) forces equality of the exact Hamilton count H. The other two carry coordinates E,S are also forced. Thus two members of this subclass cannot start even a two-count bilateral window, even with different ordered deletion hosts. A nontrivial window must have at least one seed whose deletion contains a strong block of order at least four.

## Two reverse reads expose the block boundaries that matter

Order the strong components of U=T−v. Write h_i=H(U_i), f_i=F₂(U_i) for the ordered two-slot count allowing either slot empty, and q_i=f_i/h_i. A singleton gives (h_i,q_i)=(1,2), a triangle gives (3,4). Let d_i count vertices of U_i beaten by v, so 0≤d_i≤q_i−1. The full deletion reads are P=∏h_i, W=∏f_i. If a,b count triangle and singleton blocks, these recover a from P=3^a and b from W/P=2^(2a+b).

Cut any continuation path at v. For the incoming-relaxed count I, the cases ending at v contribute P. Otherwise require the second bin to start in the original out-neighborhood of v. If that first vertex is in block i, every earlier block is entirely in the first bin (factor h_l) and every later block has two free labeled bins (factor f_l). Within a singleton or a cycle, the designated nonempty bin has equally many starts at each vertex by rotation; their sum is f_i−h_i. Thus its contribution from the allowed starts is h_i d_i. Conversely reverse time for O: it sees the complemented digits in reversed block order. This proves
```
 I/P−1 = Σ_i d_i ∏_{l>i} q_l ,
 O/P−1 = Σ_i (q_i−1−d_i) ∏_{l<i} q_l .
```

Read the first integer as a binary word of length b+2a, padding with leading zeros. A singleton writes one bit; a triangle writes its two-bit base-4 digit. Reverse and complement the padded binary word for the second integer. It becomes the first word with the two bits of each triangle swapped internally, and no other change. Therefore the differing sites identify all triangle blocks with unequal bits, uniquely: every maximal consecutive run of changed sites is tiled from its left endpoint by adjacent pairs. All other triangle blocks have equal bits, buried in the unchanged runs.

## Equal-bit triangles are exact scalar factors, not window generators

In an equal-bit triangle (00 or 11), every vertex has the same contact to v. It is therefore a homogeneous module even in T. A Hamilton path visits that module at most twice: before and after v, in each case the ordered deletion components can only move forward. In one or two runs, the ordered nonempty cover counts for this triangle are 3 and 6, versus 1 and 2 for a transitive two-chain. So replacing the equal-bit triangle by two singleton blocks of the same bit divides the answer by exactly 3, by contracting the runs. This holds for all such triangles in any order since the deletion remains ordinal. The resulting rooted board is determined by the recovered bits and the forced unequal-bit pairs. The number of removed triangles is known from P and the number of forced pairs; hence H is determined exactly. At each endpoint, if its block is a forced triangle then the corresponding starting or ending count is its known contact fraction times P. If its block is not forced, its first or last bit is unanimous across the endpoint block, whether singleton or equal-bit triangle, so the same holds. This gives E and S.

**Exact size of the rooted observation fiber within the subclass.** After removing the forced pairs, split the remaining stretches into equal-bit runs of lengths l. Every optional triangle is a disjoint adjacent pair in one such run. If a_f triangles were forced, choose exactly a−a_f optional pairs. Hence the number of nonisomorphic rooted boards in the carry fiber is the coefficient of z^(a−a_f) in
```
∏_{runs l} Σ_{j=0}^{floor(l/2)} binom(l−j,j) z^j.
```
The components of U are intrinsic and ordered, and rotations of a directed triangle are transitive on subsets of each size, so this counts actual rooted isotypes, not just presentations.

The bridge to the [automorphism tower’s named exponent](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md) is a literal paired-register decode: each single read forgets segmentation but together they recover all the segmentation that affects H. The [triangle orientation observation tower](https://github.com/eliottcassidy2000/math/blob/e6e8e5001a62e399c9ce87b3ece95977e177c3ed/research/euclid-chan-pak-observation-tower-false-symmetry-and-cycle-cover-cuts.md) is a separate exact loss of triangle signs, and the [older ternary path-sign atlas](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/chanpak_tiling_viewpoint_20261123/FIBERS.md) supplies the ordinal and intrinsic-component lens. This is a negative result only for the restricted deletion class, not a bound on general bilateral windows or Chan–Pak.

## Replay

Direct Hamilton DP checks 2,290 rooted boards of this form through rooted order nine, giving 1,756 distinct four-register keys and no exact count conflict. The smaller orders also directly verify the two radix formulas.
```js
function count(A){const n=A.length,N=1<<n,dp=new Int32Array(N*n);for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;for(let S=1;S<N;S++)for(let i=0;i<n;i++)if(dp[S*n+i])for(let j=0;j<n;j++)if(((S>>j)&1)===0&&A[i][j])dp[(S|(1<<j))*n+j]+=dp[S*n+i];let h=0;for(let j=0;j<n;j++)h+=dp[(N-1)*n+j];return h}
const M=new Map();let checked=0;
function go(L,d,n){
 if(n){const v=n,A=Array.from({length:n+1},()=>new Uint8Array(n+1));for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)A[x][y]=1;let pos=0,P=1,W=1,x=0,y=0,z=1;
  for(let t=0;t<L.length;t++){const b=L[t],q=b===1?2:4;P*=b;W*=b*q;x=q*x+d[t];y+=z*(q-1-d[t]);z*=q;if(b===3){A[pos][pos+2]=0;A[pos+2][pos]=1}for(let i=0;i<b;i++)A[v][pos+i]=+(i<d[t]),A[pos+i][v]=1-A[v][pos+i];pos+=b;}
  if(n<=6){const I=A.map(j=>j.slice()),O=A.map(j=>j.slice());for(let j=0;j<n;j++)I[j][v]=1,O[v][j]=1;if(count(I)!==P*(1+x)||count(O)!==P*(1+y))throw Error([L,d,n,x,y]);}
  let key=[P,W,x,y].join(),h=count(A);if(M.has(key)&&M.get(key)!==h)throw Error([L,d,h,M.get(key)]);M.set(key,h);checked++;
 }
 for(let b of [1,3])if(n+b<=8)for(let j=0;j<=b;j++)go([...L,b],[...d,j],n+b);
}
go([],[],0);console.log({checked,keys:M.size});
```
