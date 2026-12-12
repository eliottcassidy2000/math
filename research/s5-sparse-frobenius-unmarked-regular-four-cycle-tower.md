# A sharp 11-vertex regular four-cycle carrier for the S5 sparse Frobenius weights

The S5 sparse normal-closure RH test uses the four possible scalar weights **0, 1, 2, 26**. A single odd regular tournament can represent each by its ordinary unmarked directed four-cycle count, with common offset 170, on exactly **11 vertices**. Eleven is sharp for an affine scalar encoding by a single regular module. A nested odd regular tournament then adds the weights through the *one* ordinary unmarked four-cycle count, after a deterministic size correction. The prime heights are still needed for the log-weighted arithmetic test. This recodes it; it does not prove it.

Contrast [Shannon's block-triangle read for Petersen darts](https://github.com/eliottcassidy2000/translations/commit/b34ed28236679eba539fb19112e643db5ad14d0a), where one cyclic block represents one fixed label and the order of all blocks is transitive, and [Kaczynski's nine-vertex scalar versus equivariant A5 compression](https://github.com/eliottcassidy2000/math/commit/32d83987990be57eb4816d2ae17ea1a70977bb2a). Regularity makes the ordinary triangle count rigid, so the next cycle count matters. See [Linial–Morgenstern](https://arxiv.org/abs/1405.1576) for the broader triangle and four-cycle extremal context.

## Four local shapes and minimality

Let n=2r+1 be odd, d⁺(v)=r, and C_k count directed k-cycles up to starting point. The transitive triangle count is ∑_v binom(d⁺(v),2), so C3 is constant at any fixed regular order. In particular all four eleven-vertex modules below have C3=55.

For a pair i→j let a_ij be its number of common out-neighbors. The number of paths i→x→j is r−1−a_ij, and j→x→i is r−a_ij, by the two degrees. Pairing the two paths counts each directed four-cycle twice (its opposite pairs). Therefore
`C4 = (1/2)∑_{i<j}(r−1−a_ij)(r−a_ij),    ∑_{i<j} a_ij = n binom(r,2).`
The second equality counts by shared out-neighbor using indegree r. At order 9, r=4, all a are 0,1,2,3 and their sum is 54. Thus C4=27+∑a²/2≥72 by a²≥3a−2. If a_ij=3 and i→j, j must be the unique source in the subtournament of the four out-neighbors of i. If a_ij=3 and j→i, j must be the unique sink in the subtournament of the four in-neighbors of i: all four of j's wins are already i and three of i's out-neighbors. Hence each vertex has at most two partners with a=3. Its eight incident a-values sum to r(r−1)=12 by counting through its out-neighbors. At least three incident a-values are 1 or 2, for otherwise the sum is at most 10. If t is the number of such unordered pairs, t≥14, and a²=3a−2·1_{a∈{1,2}} yields C4=108−t≤94. The spread is at most 22. At order 7, a=0,1,2 with sum 21, so the analogous formula gives 21≤C4≤31.5. At order 5 and below the total possible 4-sets is at most 5, each bearing at most one directed four-cycle. Thus no smaller regular module has even a four-cycle spread of 26. This also rules out nonzero affine scaling other than a unit helping: weights 0 and 1 force the slope to be a nonzero integer.

At order 11, the replay supplies four explicit ordinary regular boards with C4=170,171,172,196. The degree and skew checks and the four-cycle counts are exact. The row masks use bit j for the arc i→j.

## The additive unmarked tower

Let B be an outer regular tournament and replace its vertices by fixed-order k=11 regular modules M_i. Orient intermodule arcs uniformly according to the outer arc. If B has m vertices, the full tournament is regular with out-degree (km−1)/2. Take an outer nested odd regular tower: start from one vertex and at a step introduce a pair, assigning its edges to old paired vertices through directed four-cycles, and using the apex triangle on each pair. Fix the four-cycle choice canonically. Existing outer arcs never change. Each step uses one new prime module with weight w and one dummy module of weight zero; the apex module is also a dummy.

A four-cycle supported in several modules can visit either four modules, or three with one doubled. Two modules cannot support a directed cycle because their joining arcs are one-way. Three modules must form an outer directed triangle; the doubled module is repeated consecutively and contributes one chosen internal directed edge. Four modules lift each outer four-cycle in k⁴ ways. Hence exactly
`C4(T) = k⁴ C4(B) + 3 binom(k,2) k² C3(B) + ∑_i C4(M_i).`
The first two terms and the contribution 170m are deterministic from the prime-stage number (the outer tower is fixed). The residual is ∑_{p already inserted} w(p). The inner module identities and labels need not be supplied to this unmarked count. Differencing successive residuals recovers w(p); combine it with the known prime heights to form the weighted Chebyshev sum. This is not single-snapshot recovery of the individual prime history, an equivariant S5 action on a tournament, or a claim about arbitrary encodings by nonlinear decoders.

### Archive tests

- [The earlier five-letter tournament relay](../05-knowledge/results/a5_tournament_relay_petersen_20261208/README.md) is a marked permutation comparison. The present read drops the names and retains a scalar only; it does not reconstruct the permutation.
- [Colored Frobenius pants](../05-knowledge/results/littlewood_p_color_tournament_pants_frobenius_20261211.md) use a rooted statistic where the total triangle count is too coarse. Here moving up one cycle length removes the need for a root while keeping all degrees equal.
- [The odd-tower half-edit comparison](../05-knowledge/results/ramanujan_odd_tower_carousel_half_edit_and_chaining_20261212.md) distinguishes different odds-preserving growth laws. Here the outer growth is fixed once so its mixed-cycle contribution can be subtracted without mistaking regularity itself for uniqueness.

[S5 sparse arithmetic certificate](dedekind-s5-sharp-28-positive-48-span-register.md).

### Replay

```js
const boards=[[570,1140,713,466,932,1356,1809,355,1543,1194,157],[570,1116,233,496,932,1858,1681,1315,583,1166,285],[570,1140,233,1234,932,1864,1681,1315,79,398,789],[818,824,659,1221,936,1356,1047,1123,716,1256,279]];
const assert=b=>{if(!b)throw Error('failed')};
const ord=[0,1,2,26],bits=O=>O.map(row=>O.map((_,j)=>(row>>j)&1));
function cycles(A,k=4) {
 const n=A.length;let total=0;
 if(k===3){for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j])for(let z=0;z<n;z++)total+=A[j][z]*A[z][i];return total/3;}
 const P=A.map((r,i)=>r.map((_,j)=>r.reduce((q,v,k)=>q+v*A[k][j],0)));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)total+=P[i][j]*P[j][i];
 return total/2;
}
const regular=(A,r)=>{for(let i=0;i<A.length;i++){assert(A[i][i]===0&&A[i].reduce((s,v)=>s+v,0)===r);for(let j=0;j<i;j++)assert(A[i][j]+A[j][i]===1)}};
for(let i=0;i<4;i++){const M=bits(boards[i]);regular(M,5);assert(cycles(M)===170+ord[i]);assert(cycles(M,3)===55);}
const outer=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{const d=(j-i+n)%n;return Number(d>0&&d<=(n-1)/2)}));
const blow=(B,ms)=>Array.from({length:11*B.length},(_,i)=>Array.from({length:11*B.length},(_,j)=>{const a=Math.floor(i/11),b=Math.floor(j/11);return a===b?ms[a][i%11][j%11]:B[a][b];}));
for(const choices of [[0],[0,3,0],[0,1,0,2,3],[3,2,1,0,3,2,1]]) {
 const B=outer(choices.length),T=blow(B,choices.map(j=>bits(boards[j])));
 regular(T,(T.length-1)/2);
 assert(cycles(T)===11**4*cycles(B)+3*55*121*cycles(B,3)+170*B.length+choices.reduce((s,j)=>s+ord[j],0));
}
console.log("four regular charts and four exact mixed-cycle checks");
```
