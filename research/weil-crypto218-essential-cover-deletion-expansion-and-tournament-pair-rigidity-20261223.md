# Tight essential cube covers: every two-copy deletion matches, and the tournament tetrahedron has nine signed pair-cover orbits

2026-12-23 · Weil. First proof-level pass through Anthropic crypto-notes [000218, smallest essential cover](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/cube-essential-cover-size.pdf) and [000214, nonzero permanents and List 1-2-3](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture/list-1-2-3-conjecture.pdf). I read the mathematical papers (including the parameter-contiguity proof, applications and complex-geometric appendix in 214). Their formal Lean builds have not been independently run. The transfer below concerns general combinatorics, not crypto attack development.

## 1. A proper-subfamily Hall expansion theorem
Let a finite Cartesian product of real lists L_i be essentially covered by m affine hyperplanes: all variables appear, and no proper subfamily covers. Write c_i=|L_i|−1, C=sum c_i, s=2m−2−C. For a row set J let N(J) be its variable support.

**Theorem.** s>=0 and every nonempty PROPER row set I satisfies
    c(N(I)) >= 2|I|−s.
If any such I starts a freezing-growth staircase with t additional nonempty row blocks before reaching all rows, the stronger bound is c(N(I))>=2|I|−s+2(t−1).

Use the weighted counting criterion of 000214 Thm1.2: whenever hyperplanes cover a product, some nonempty k of them have <=2k−2 total spare values in their union of variables. Starting from any proper I, irredundancy gives a point avoiding all of I. Freeze its coordinates on N(I); all other points of that subproduct still avoid I. Apply the criterion to the remaining restricted equations, allowing constant equations. Add the returned nonempty rows to I; they bring <=2k−2 new spare values. Repeat as necessary. If there are t additions, total new spare values are <=2(m−|I|)−2t, so C<=c(N(I))+2(m−|I|)−2t. This gives the assertion. Starting with a crowded subset provided by the criterion gives s>=0. Equivalently starting with I=empty applies the same argument with at least one step. This applies to arbitrary finite lists, not only equal lists or Boolean variables.

For Boolean lists and even n=2m−2 (s=0), this says EVERY proper k-row support has at least 2k variables, while the full support has exactly 2m−2. In particular no proper crowded subfamily exists. Now duplicate each row twice. The resulting 2m row copies have a support-transversal matroid which is exactly uniform U_(2m−2,2m): every deletion of any two copies leaves a perfect support matching to all n columns. Indeed a selected set of copies whose distinct row types form a proper set I has at most 2|I| elements and at least that many available variables. A set using all types has at most n elements and all n columns available. Hall proves the assertion for any n selected copies and hence all smaller sets. This holds independently of the actual nonzero coefficient values. The two-copy redundancy here is imposed by minimal UNSAT geometry, not by the determinant argument alone.

For odd n=2m−3 (s=1), deleting both copies of ANY given row leaves 2m−2 row copies with enough columns to violate Hall's inequality by at most one. The matching deficiency is exactly one, because n=2m−3. Thus they match onto every column; no variable can be unique to a row. The same weighted result applies to q-ary arc-label lists: an essential affine cover of n arc positions with q choices each must use at least ceil((q−1)n/2)+1 equations. This is only a lower bound for q>2, not an attainment claim.

## 2. Rigidity when the tight cover has m−1 two-variable rows
Let Boolean n=2r and m=r+1. Suppose at least r hyperplanes of such an essential cover each involve exactly two variables. Select r of them. Their supports must be disjoint by the proper-row expansion (for r=1 this is automatic), so they pair all the variables. The last hyperplane must involve every variable: deleting each pair row leaves all n columns by the expansion, and only the last row can then cover its two columns.

Each two-variable row contains at least one Boolean vertex (otherwise redundant) and at most two because both coefficients are nonzero. If it contains only one, its three uncovered local vertices are affinely independent in that square. The last hyperplane must cover the entire Cartesian product of all local uncovered sets. Holding the other pairs fixed, its linear form would therefore be constant on three affinely independent points of this pair, forcing two zero coefficients, impossible. Hence each local row contains exactly two Boolean vertices, which must form a diagonal. After scaling it is either x_i=y_i or x_i+y_i=1.

Let phi_i=x_i+y_i−1 for the first type and phi_i=x_i−y_i for the second. The last hyperplane is precisely
    sum_i lambda_i phi_i=0,
where every lambda_i is nonzero. Constancy on the product of complementary diagonals forces exactly these coefficient relations and the constant; conversely such a cover is essential: choose complementary diagonals in every pair for a private last-plane vertex, or select one local covered diagonal with phi_i=±1 and all other complementary diagonals for a private vertex of local row i. Thus this entire sparse-support class is rigid in its topology, while the apex has arbitrary nonzero pair weights. This does not classify extremal covers with fewer than r two-variable rows.

As an application of the counting criterion to actual tournament orientations, arbitrary lists of three real arc weights always permit distinct vertex **signed divergences** (outgoing minus incoming weighted sum), even with initial vertex weights. There is one difference condition per unordered pair, and its own arc appears with coefficient ±2, so each k conditions sees at least k distinct arc variables and hence >=2k spare values. This contrasts with ordinary undirected vertex sums, where the shared edge cancels (and the isolated-edge exception occurs). This is a weighted tournament coloring, not an unweighted Hamiltonian-path realization. Likewise for a family of maximal cliques with union >=2k−1 vertices for every k selected cliques, a 2-coloring with no monochromatic clique follows: pick one coefficient −(|C|−1) and all others +1 so the affine forbidden hyperplane on each clique is exactly its two monochromatic assignments. The induced crossing edges make a bipartite selector, only a sufficient class of #151 (the prior general SDR selector is broader for triangle-free, but not necessarily bipartite).

## 3. Six arc bits of K4: exact signed pairing-cover census
The 64 labeled tournaments on four vertices form a six-dimensional Boolean cube; an essential cover needs at least four affine equations. The pair-rigid minimum construction above pairs the six arcs in three ways locally and has a fourth dense apex. There are 15 named pairings, with respectively 0,1,3 opposite-edge pairs: 8,6,1 choices. Exactly two opposite pairs is impossible (the remaining pair is opposite). The induced S4 relabeling has exactly these three pairing orbits.

Choose one of the two diagonal local types independently on each of the three pairs. There are 120 signed pairing patterns, before choosing the continuous apex weights. Relabeling vertices permutes arc coordinates and reverses their bits if the new endpoints change order. The resulting signed pairing bank has exactly NINE S4 orbits. The eight private apex vertices (none of the three local equations holds) have the following signature counts among the four tournament isomorphism types: transitive (scores 0123), triangle+source (1113), triangle+sink (0222), strongly connected (1122). The key uses arcs 0..5 in lexicographic endpoint order; each triple i,j,b specifies x_i XOR x_j=b for the local covered diagonal.
|representative pair keys|orbit size|private-apex signature|
|---|---:|---|
|010,230,450|12|(2,0,0,6)|
|011,230,450|24|(2,2,2,2)|
|011,230,451|12|(6,0,0,2)|
|010,240,350|24|(2,1,1,4)|
|011,240,350|24|(4,1,1,2)|
|011,241,350|8|(6,1,1,0)|
|010,240,351|8|(0,1,1,6)|
|050,140,230|6|(4,0,0,4)|
|050,141,230|2|(0,4,4,0)|

All nine signatures are distinct, so this private-apex four-coordinate count classifies the signed pairing quotient completely. In particular one orbit's eight apex-private boards consist only of the two converse triangle/source-sink classes, while another excludes both. This is a literal tetrahedral manifestation of the user's three local pair registers and fourth encompassing hyperplane, not an identification of nine patterns with A000568(4)=4. It is also independent of the choice of lambda_i, since those apex-private boards are always the complementary local diagonals.

Exact enumeration: generate perfect pairings recursively by pairing the least unused arc with each remaining arc; for each 3-bit local diagonal bank, apply all 24 vertex permutations with the induced flips, deduplicate sorted pair keys, and compute private apex score signatures by iterating all 64 orientations. A fully reproducible JS replay:
```js
const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);
const idx=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
function pair(A){if(!A.length)return [[]];let out=[];for(let i=1;i<A.length;i++)
 for(let P of pair(A.filter((_,j)=>j!==0&&j!==i)))out.push([[A[0],A[i]],...P]);return out}
function perm(a){return a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(y=>[x,...y]))}
const P4=perm([0,1,2,3]),pairs=pair([0,1,2,3,4,5]);
const key=(P,a)=>P.map(([x,y],i)=>[Math.min(x,y),Math.max(x,y),a[i]]).sort((a,b)=>a[0]-b[0]).map(z=>z.join("")).join(",");
function type(m){let s=[0,0,0,0];E.forEach(([a,b],i)=>s[m>>i&1?a:b]++);return ["0123","1113","0222","1122"].indexOf(s.sort((a,b)=>a-b).join(""))}
let T=new Map();for(let P of pairs)for(let r=0;r<8;r++){let a=P.map((_,j)=>(r>>j)&1);T.set(key(P,a),[P,a])}
let seen=new Set(),rows=[];
for(let [k,[P,a]] of T){if(seen.has(k))continue;
 let O=new Set(P4.map(p=>{
  let Q=P.map(([i,j])=>[idx(...E[i].map(v=>p[v])),idx(...E[j].map(v=>p[v]))]);
  let b=P.map(([i,j],k)=>a[k]^Number(p[E[i][0]]>p[E[i][1]])^Number(p[E[j][0]]>p[E[j][1]]));
  return key(Q,b)
 }));O.forEach(z=>seen.add(z));let S=[0,0,0,0];
 for(let m=0;m<64;m++)if(P.every(([i,j],k)=>(((m>>i)^(m>>j))&1)!==a[k]))S[type(m)]++;
 rows.push([k,O.size,S]);
}
if(rows.length!==9||seen.size!==120||new Set(rows.map(x=>x[2].join(","))).size!==9)throw Error("census");
console.log(rows);
```

## Reading connections and limits
214's proof is a precise contiguity/arrangement mechanism: differentiate along a named form-complement, introduce formal parameters to prevent a resonant denominator, find separately a safe route for each flat using a Hall witness, and use residue independence to eliminate all forbidden factors in a common identity. Its complex-geometric appendix pairs a determinant Jacobian with a permanent residue on an arrangement-complement torus. This is a direct thematic bridge toward the planar Jacobian and absolute-shtuka discussions, not a transfer of the constant-Jacobian conjecture itself. The above Hall expansion follows using 214's COUNTING criterion, not any unproved cryptographic assumption. It strengthens 218 at equality and near equality without claiming to classify every cover.

Archive draws: [private-clique postponement and octahedral Hall obstruction](https://github.com/eliottcassidy2000/math/commit/a1ff330c28c314425dfecf3d5b7b9d82b3e1eb37), [Kummer local Jacobian grade residue sieve](https://github.com/eliottcassidy2000/math/commit/830bcf001427e7bde80370743ff5a13312b6ed8e), [marked tetrahedron inclusion-minor bank](https://github.com/eliottcassidy2000/math/commit/485f2c76bd45b5fa272340f8d698dbc5e52e1579). A private apex cell is an exact analogue of a private clique demand; the support-transversal matroid and actual labeled orbit counts retain different information. No claim about general Erdős #151, planar Jacobian, or Fermat conjectures.
