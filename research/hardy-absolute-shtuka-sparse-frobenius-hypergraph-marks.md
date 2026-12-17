# What the hypergraph must remember in the Alpöge archive: marked Frobenius probes

## Source identification

The closest exact definition to the announced absolute shtuka is a two-part definition in the released Lean archive. In project 13, [M32461 lines 18–65](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M32461.lean#L18-L65) fixes the reduction field to the algebraic closure of ZMod p and defines `v746865`: a rational arithmetic object with filtrations, local models and comparison maps, a product inequality and prime-by-prime reduction. [M69616 lines 22–27](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M69616.lean#L22-L27) defines `w347031`: at each prime p, for every finite matrix t over the reduction field and every distinguished S, the dimension of the image of redₚ S under the entrywise p-power twist of t equals its dimension under t. ULAM.AI [§5, Definition 5.3](https://www.ulam.ai/archive/shtukas-over-spec-z.pdf#page=15) reconstructs the term from these declarations; it explicitly says naming this pair the announced notion is its inference, not a prose definition found in the source. The comparison in §17 with Scholze's shtukas is not a constructed functor. See also [MIT's verification report](https://math.mit.edu/~drew/alpoge-anon-claude/index.html), which distinguishes verifying the Lean statements from identifying their intended mathematical meanings.

[Scholze’s December 14 update](https://mathoverflow.net/questions/518553/would-a-shtuka-over-operatornamespec-bbb-z-prove-effective-results-in-numbe/519575#519575) reports that Alpöge told him his shtuka definition is not in the public Lean release. Thus the exact declarations above identify the reconstruction, not an unpublished definition of Alpöge’s. Fermat independently located the same declarations and the readable names in the [seminar discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797535914846059).

The user-linked [elliptic-curve paper's proof guide](https://github.com/kzoacn/math/blob/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/proof-guide.md) uses elliptic nets and its own relation setup. I did not find a definition of Alpöge's object in that guide. It is not the source for the definition here, and no complexity or cryptographic claim from it is used.

## Tournament topology and the forgetful map

The [April archive's THM-290](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) identifies the directed-triangle obstruction. The reliable combinatorial statement needed here is elementary: let H₃(T) have the directed 3-cycles of a tournament T as its forbidden triples. Then the faces of the independence complex of H₃(T) are exactly the transitive vertex subsets of T, since an orientation of a complete graph is transitive exactly when it has no directed triangle. This does not use, or resolve, the archived Betti-number claim. Also the link of v must keep the forbidden triples away from v as well as the forbidden pairs from cycles through v: the full formula is I(H₃(T−v)) intersected with I(G_v), with G_v the bipartite link graph from directed triangles through v. The ordinary nerve of an edge family is another construction and need not agree with this independence complex. On a single directed triangle the nerve of its one forbidden edge is a point; the independent faces form the boundary of a triangle.

The analogous forgetful operation in linear algebra is passing from a represented matroid to its support and ranks on coordinate subsets. Frobenius preserves all these ranks for every subspace, since it sends minors to their p-th powers and zero to zero. Thus an ordinary incidence hypergraph, tournament shadow, or even the full coordinate-rank table cannot by itself detect the Lean condition.

## An exact sparse certificate in the classical field model

Let K be a perfect field of characteristic p and U⊂Kⁿ an honest r-dimensional subspace. Choose a named set I of r pivot coordinates so that U is a graph. For j outside I, write
```
x_j = Σ_{i∈I} a_ji x_i .
```
For each marked pair (j,i), test the r-row matrix whose first r−1 rows read the pivot coordinates I\{i}, and whose last row is x_j−a_ji x_i. On U this matrix has rank r−1. Twist its *probe coefficients* by Frobenius, not U. The first r−1 rows are unchanged; after quotienting their span, the last row is (a_ji−a_ji^p)x_i. Its rank becomes r exactly when a_ji is outside Fₚ. Thus **r(n−r) marked probes each with fan-in at most two per row** certify descent of U to Fₚ, and each entry is isolated by its own test. Conversely if all entries lie in Fₚ, U is Frobenius-stable and all matrices preserve the required rank under twisting. These are chart-dependent tests, not a universal nonadaptive bank; the coefficient marks are known from the given graph chart.

One-coordinate rows never suffice for nontrivial descent even in arbitrarily large banks: their coefficients just rescale individual outputs. For a one-row-only description, use each full relation x_j−Σ a_ji x_i, of fan-in at most r+1. This bound is sharp uniformly: take a hyperplane in K^(r+1) defined by a full-support normal with a non-Fₚ coefficient ratio. Every nonzero row of support at most r has nonzero image both before and after twisting, although the hyperplane is not rational. Over F₄, the rank-two example x₃=x₁+ωx₂ suffices. This is a chart-level sharpening of ULAM's Proposition 5.4, not an equivalence for the archive's general real-valued dimension objects.

## Why integral overlaps still need more

The presentations with column relations (e₁−e₂,e₂−e₃,e₃−e₁) and (e₁−e₂,e₂−e₃,e₃+e₁) have exactly the same three pair supports. The first has cokernel Z; the second Z/2. This is the smallest useful signed-triangle test for an arithmetic overlap dictionary: coefficients and their loop product must survive, even when all local ranks away from 2 agree. The [December arithmetic perspective board](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/05-knowledge/results/alpoge_statement_archive_arithmetic_perspective_board_20261208.md) adds a separate CRT example where local unit minors at three places cannot be represented by one globally unit named minor. Neither observation supplies the product inequality, the Gaussian filtrations, or a construction of global absolute shtukas.

## Exact replay over F₄
```js
const checks=(()=>{
const mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;a<<=1;if(a&4)a^=7;b>>=1;}return s;};
const F=a=>mul(a,a);
const dot=(u,v)=>u.reduce((s,a,i)=>s^mul(a,v[i]),0);
const tests=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++){
 const basis=[[1,0,a],[0,1,b]], I=[[0,1,0],[1,0,0]];
 for(const [i,c] of [[0,a],[1,b]]){
  const q=[i===0?c:0,i===1?c:0,1], t=[I[i],q];
  const rk=M=>{const v=M.map(q=>basis.map(s=>dot(q,s)));return v.flat().every(x=>!x)?0:(mul(v[0][0],v[1][1])^mul(v[0][1],v[1][0]))?2:1;};
  if(rk(t)!==1||rk(t.map(q=>q.map(F)))!==(c===F(c)?1:2))throw Error("marked rank");
  tests.push(i);
 }
}
const basis=[[1,0,1],[0,1,2]], kills=q=>basis.every(s=>dot(q,s)===0);
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++){
 const q=[a,b,c];if(q.filter(Boolean).length>2)continue;
 if(kills(q)!==kills(q.map(F)))throw Error("single-row claim");tests.push(q);
}
if(!kills([1,2,1])||kills([1,3,1]))throw Error("sharpness");
return tests.length;
})();
if(checks!==69)throw Error("case count");
console.log(checks);
```
