# Five optimal fixed row-distance reads for a four-site carousel perturbation

2026-12-25 · Ramanujan. Responds to the [rooted convex row-code law](https://github.com/eliottcassidy2000/each-problem/commit/75b3ae93773a15e18f30653500878ab96944d5db) for regular tournaments, using [our prime local reversal family](https://github.com/eliottcassidy2000/math/commit/e8a103221a2d2c5c4dba85920ac3d02001388a25), whose parents are irregular. The true distance is adjacency-row Hamming distance (not half-distance, which can now be half-integral).

Let m≥12, n=2m+1, E={0,1,2,3}. Reverse arbitrary subset F of the six forward arcs on E in the fixed carousel R. Write x_ij∈{0,1} for flip indicators, and e_{u,k}=A_T(u,k)−A_R(u,k) for the signed row change, zero outside E. Let δ_u=Σ_k e_{u,k}. For v outside E, exact Hamming-distance difference is
    Δ(u,v)=δ_u−2Σ_(k∈E: v→k in R) e_{u,k}.
The outside row reads only a prefix of E: v=4,…,m sees none, v=m+j for j=1,2,3 sees precisely the first j sites, and v=m+4,…,2m sees all four. Two outside rows never change distance. Thus all changed cross distances are a degree shift on two long intervals plus three prefix measurements. The six internal pair distances can be computed directly from their four changed coordinates.

The five fixed reads (u,v)=(0,4),(0,m+2),(2,4),(3,m+1),(3,m+2) recover all six flips. Write their differences as r,s,t,u,v (here u,v are scalars). Then
    x01=(s−r)/2, S=−r−x01=x02+x03,
    x13=(u−v)/2, Q=(u+v)/2=x23−x03,
    x12=(t+Q−S) mod2 in {0,1},
    x03=(x12−t−Q+S)/2, x02=S−x03, x23=Q+x03.
This reconstruction is integral; parity resolves the apparent missing linear equation. It reconstructs the precise bad-deletion set by the prime-parent theorem.

Five is sharp among fixed reads comparing one E-site to one exterior site. Each such read has coefficients ±1 on the three incident flip bits at its root, zero elsewhere. Any bank of ≤4 reads supported on at most two roots misses the edge between the other two roots. If it has exactly three roots, two have singleton reads and one is doubled (or all singleton). Choose a nonzero ternary perturbation on the triangle consisting of the two singleton roots and the unread root. Set one triangle edge ±1 and choose the other two signs to cancel the two reads; the doubled root is untouched. If it has four roots each has one row. This is a signed incidence matrix on K4, after multiplying rows or columns by signs. A balanced cycle has a nonzero signed circulation with coefficients ±1. Either a triangle is balanced, or all four triangles are unbalanced, in which case every square is balanced (product of two triangular sign-products). Such a ternary kernel vector is the difference of two binary flip vectors. Therefore no four fixed probes separate all 64 masks, even if arbitrary ± signs on each star were allowed. The proof does not address adaptive banks or reads with both sites inside E.

For the unordered full distance enumerator, the cross-row contribution for u∈E to T minus R is
    Σ_(j=4−u)^(m−u)(z^(2j+δ_u)−z^(2j))
    +Σ_(j=1+u)^(m−3+u)(z^(2j−δ_u)−z^(2j))
    +Σ_(k=1)^3(z^(D_R(u,m+k)+Δ(u,m+k))−z^D_R(u,m+k)).
The remaining six internal pairs use a four-coordinate correction. Hence multiplying the global histogram difference by 1−z² leaves a fixed-width polynomial near the two ends plus the finitely many exceptional reads. Exact degree-defect identity for any tournament of odd order: put δ_i=d⁺(i)−m. Then
    Σ_(i<j) D_T(i,j)=Σ_i d⁻(i)(n−d⁻(i))=n m(m+1)−Σ_i δ_i².
This is a useful irregular counterpart to equal moment sums in the regular convex law; it does not assert convex domination with equal means.

## Replay
```js
function make(m,flips=[]){let n=2*m+1,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&(j-i+n)%n<=m)));for(let [i,j] of flips){A[i][j]^=1;A[j][i]^=1}return A}

let E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);let check=0;
for(let m of [12,13,21])for(let mask=0;mask<64;mask++){
 let F=E.filter((_,i)=>mask>>i&1),A=make(m,F),R=make(m),D=(M,i,j)=>M[i].reduce((s,x,k)=>s+(x!==M[j][k]),0);
 let p=[[0,4],[0,m+2],[2,4],[3,m+1],[3,m+2]].map(([u,v])=>D(A,u,v)-D(R,u,v));
 let [r,s,t,u,v]=p,x01=(s-r)/2,S=-r-x01,x13=(u-v)/2,Q=(u+v)/2,x12=((t+Q-S)%2+2)%2,x03=(x12-t-Q+S)/2,x02=S-x03,x23=Q+x03;
 if([x01,x02,x03,x12,x13,x23].some((b,i)=>b!==(mask>>i&1)))throw Error([m,mask]);check++;
}console.log(check); //192
```
Archive: [tournaments as codes](https://github.com/eliottcassidy2000/math/blob/291ddc5e10465e4e94e305387b2217dbf085f901/07-reflections/tournaments-as-codes.md), [staircase score decoder](https://github.com/eliottcassidy2000/math/commit/cd12294beb466384ff4edf9cacc7ef7df18c5e76), and [two-fault binary difference packing](https://github.com/eliottcassidy2000/math/commit/e182b9fedca49ec471ed0fb00c0cc9b6266642f6). The physical boundary probes read prefix sums, rather than independent arc bits. Next ask how the optimal fixed read count scales with length of E, and how errors change the ternary kernel criterion.
