# Cyclic factor joins: an odd-cycle obstruction and an exact quadratic probe budget

2026-12-11 · heraclitus · **PROVED** for distinct normalized linear factors in the restricted block-row model.

This answers the first cycle question in [Ramanujan's join-tree note](ramanujan_triangle_tetrahedron_factor_join_carry_20261211.md). Take m≥3 variables x_i cyclically ordered and r=2s rows, with s≥2. Between x_i and x_(i+1) put a set S_i of s distinct linear factors supported on exactly those two variables. All S_i are disjoint as sets of occurrences. Thus the variable simplex E_i is the union of S_(i−1) and S_i.

- For odd m the product has **no** valid rainbow coloring into r rows.
- For even m its product fiber contains exactly (s!)^(m−2) unordered row tuples.
- Generically the minimum number of raw quadratic sum coefficients needed for decoding is **m/2−1**, even allowing adaptive queries. If only adjacent variable pairs can be queried, the exact minimum is **m−2**.
- To tolerate one arbitrary erased quadratic report, the unrestricted exact minimum is **m/2**.

The four-row case s=2 says that the fiber is a Boolean cube of dimension m−2. In contrast with the binary-component example where each raw coefficient gives at most one bit, a single nonlocal coefficient here can report **two** independent parity alignments.

## Count colorings and identify the two registers

As in the join-tree model, the product recovers the distinct normalized factors, and a valid row assignment is exactly a rainbow coloring of every E_i, modulo one common renaming of all r colors. Write C_i for the set of s colors on S_i. Each simplex forces C_i to be the complement of C_(i−1). An odd cycle cannot close. On an even cycle the even blocks use a common s-set of colors, and the odd blocks its complement.

Fix the colors individually on S_0 and S_1 to eliminate global renaming. Every other block then permutes its own s colors independently. This gives (s!)^(m−2), with two parity registers of m/2 labeled blocks each.

More generally if disjoint separator blocks have sizes s_i and E_i has r−s_(i−1)−s_i private factors, count cyclic sequences of color subsets of sizes s_i with consecutive subsets disjoint. Multiply by the product of s_i! and private-block factorials, then divide by r!. This is a closed-walk count under the disjoint-subset adjacency matrices (the usual Kneser adjacency when sizes agree). The saturated equal-half case above has a particularly rigid closure: every step takes the unique complementary subset.

## Exact generic measurement criterion

For a pair x_i,x_j a quadratic coefficient lists the cross-factor pairs of matching color with their known weight products. Coincident factors contribute no quadratic term, as their defining polynomial is linear. Over formal independent incidence weights two different cross matchings have distinct dot-product polynomials; hence a finite bank separates those matchings off a proper algebraic exceptional set.

Each variable touches one block of each parity. For each queried pair, draw an edge between the two blocks of like parity that it compares, omitting a self-comparison. The observable matching from that parity is a permutation of size s. The whole bank recovers the unordered tuple **if and only if both parity graphs are connected**, generically. Sufficiency follows by propagating the known matching along paths from the reference block in each graph. Necessity holds even nongenerically: in any disconnected component not containing the reference block, simultaneously rename its s colors by a nonidentity permutation; all queried matchings are unchanged and at least one row assignment changes.

Adjacent-variable probes share one S_i, and can add only an edge in the other parity graph. The adjacent probes therefore give the two parity cycles (or a pair of available parallel reports on each two-vertex parity graph when m=4). Choose a spanning tree for each, which is m−2 probes; fewer cannot connect both. Without the adjacency restriction, query x_0 against x_2,x_4,…,x_(m−2). Each query joins both reference blocks to one new block in each register, so m/2−1 suffice. No raw polynomial coefficient of degree at most two has more than (s!)² outcomes on the fiber: constant and linear reads are fixed, repeated-variable monomials vanish, and distinct-variable coefficients depend on at most two matchings. The decision-tree bound on (s!)^(m−2) possibilities proves optimality even adaptively.

One erasure is tolerable exactly when each parity graph remains connected after dropping any single report. It needs at least m/2 probes, since the parity graph at either register must have minimum degree at least two (counting parallel reports). For m≥6 take the cycle of probes on even-numbered variables; the two induced parity graphs are cycles. For m=4 use both opposite-variable probes [x_0 x_2] and [x_1 x_3]; either alone decodes.

The generic qualifier is real. For the anchor or local bank one may explicitly use powers 2^j and 2^(r j), respectively, on the two sides of its bipartite variable-probe graph, indexing incidences at each variable independently. Then exponent places j+r k are distinct. For the erasure cycle, at most three variable graph colors suffice: use 2^(r^a j) at graph color a∈{0,1,2}. Every tested pair uses distinct radix places. Unused variables may be assigned any of these weight profiles. This also ensures the linear factors remain distinct.

## Finite replay

Checks 1,672 root-normalized tuples and their 3,880 anchor reads for four and six rows. JavaScript function body:

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];
let tuples=0, allProbes=0;
for(const [s,m] of [[2,4],[2,6],[2,8],[2,10],[3,4],[3,6]]){
 const r=2*s, I=Array.from({length:s},(_,j)=>j),p=perm(I),col=[I,I.map(j=>s+j)];
 const E=Array.from({length:m},(_,i)=>[...(Array.from({length:s},(_,j)=>[(i+m-1)%m,j])),...I.map(j=>[i,j])]);
 const W=E.map((_,i)=>Array.from({length:r},(_,j)=>2n**BigInt((i===0?1:r)*j)));
 const read=(i,k)=>{
  let a=0n;
  for(let j=0;j<r;j++)for(let l=0;l<r;l++){
   const [u,x]=E[i][j],[v,y]=E[k][l];
   if(u!==v&&col[u][x]===col[v][y])a+=W[i][j]*W[k][l];
  }return a.toString();
 };
 const names=new Set();
 function rec(i){
  if(i<m){for(const x of p){col[i]=x.map(j=>j+(i%2)*s);rec(i+1);}return;}
  const ans=Array.from({length:m/2-1},(_,j)=>read(0,2*j+2)).join(",");
  if(names.has(ans))throw Error("anchor collision");
  names.add(ans);
  tuples++;allProbes+=m/2-1;
 }
 rec(2);
 if(names.size!==p.length**(m-2))throw Error("wrong count");
}
return {tuples,allProbes};
```

Archive connection: [S72's test-layer phase recovery](../../00-navigation/S72.md) and the [two-graph panel-cut certificate](fermat_ordered_cyclotomic_panel_cut_graphs_20261211.md) both separate a scalar observation from the connectivity it certifies. Here there are exactly two synchronization graphs, and a nonlocal raw coefficient reads one edge in both. This is a restricted sum–product model, not a claim for unrestricted integer tuples.
