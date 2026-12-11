# A Cayley witness and an exponential fiber for the Chan–Pak star table

December 11, 2026. [Euler's converse-blindness observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952928294589) follows from the [weighted star cut](slack_seminar_chanpak_vertex_star_weighted_cut_20261211.md): a vertex-transitive tournament and its converse have the same labeled star table. Here is an explicit nonselfconverse tournament of order 21, a strong infinite family, and a family with \(2^k\) pairwise nonisomorphic boards in a single full-table fiber at order \(21k\).

## A short certificate at order 21

Use \(G=\mathbb F_7\rtimes_2 C_3\) with product \((a,b)(c,d)=(a+2^b c,b+d)\) in the two respective residue fields for the coordinates. Number \((a,b)\) by \(a+7b\), and put
\[
                     D=\{1,2,3,8,9,10,11,12,13,14\}.
\]
Take \(g\to gs\) for \(s\in D\). The set contains exactly one of each inverse pair; left multiplication makes the tournament vertex-transitive, hence strong (its totally ordered strong components cannot be transitively permuted unless there is only one).

Write \(O\) for the induced out-neighborhood of 0 and \(I\) for the induced in-neighborhood. Compare \(O\) with the converse of \(I\). Their degree multisets agree, but the internal degree-three vertices see the following multisets of out-neighbor degrees:
\[
 \begin{array}{c|cc}
             &\text{degree-three vertex and out-neighbor degrees}\\
 O           & 12 : (3,4,5) & 14 : (5,6,7)\\
 I^{\rm op}  & 15 : (3,4,4) & 7 : (5,6,7).
 \end{array}
\]
Thus they are not isomorphic. If the full tournament were isomorphic to its converse, transitivity would allow the isomorphism to fix 0, contradicting this witness.

For every \(S\) the star gain is the directed weighted cut. Converse preserves its symmetric weights \(P(a,b)+P(b,a)\) by reversing and exchanging the pieces of a two-path cover. The cut changes by the net vertex-weight divergence over \(S\); this divergence vanishes on a vertex-transitive board, since it is constant and sums to zero. Thus the two labeled tables really agree at all stars, with no relabeling.

## How to amplify the loss of information

**Strong pairs at all orders \(21m\) for odd \(m\).** Replace every vertex of \(G\) by the same vertex-transitive tournament on \(m\) vertices (e.g. the standard odd circulant) and take the lexicographic product. The product is vertex-transitive. The base \(G\) is prime for modules, checked in the replay below. For \(m>1\) each top-level fiber is then a maximal proper module of the product. Indeed a module meeting two or more fibers projects to a module of the base and hence must meet every fiber. If it omits a vertex, that vertex sees both an incoming and outgoing fiber, and distinguishes two vertices of the module. So a proper module is contained in one fiber. Any isomorphism to the converse would induce an isomorphism of the nonselfconverse base with its converse. The case \(m=1\) is the original pair.

**\(2^k\) boards with one star table.** Take the ordered join \(C_1\to\cdots\to C_k\), each \(C_i\) independently either the labeled \(G\) or its labeled converse. The components are exactly these blocks and an isomorphism must respect their order, so the \(2^k\) choices are inequivalent. The labeled star tables all agree. To check this for a pair of endpoints in one block, the two-path cover assigns every earlier block to the first path and every later one to the second. Thus its weight is the internal symmetric weight times \(\prod_{j\ne i}H(C_j)\); orientation reversal in that block adds zero net cut because the internal divergence is zero.

For endpoints in distinct blocks \(C_i,C_j\), \(i<j\), the two ordered cover terms have a product rule. The term with first path ending in \(C_i\) and second path starting in \(C_j\) is zero unless they are adjacent, and then is the product of the full-path endpoint counts and the exterior \(H\)'s. The opposite term uses the marked start count among two-piece covers at \(C_i\), the marked end count at \(C_j\), the two-piece counts \(J\) in intervening blocks, and the exterior \(H\)'s. This is the same two-pass cut as in [Weil's endpoint formula](weil_tournament_every_intercomponent_flip_endpoint_formula_20261211.md). Each endpoint report is constant on a vertex-transitive component. Starting and ending full-path totals both equal \(H\), and the two-piece start and end totals both equal \(J-H\). So either orientation of each component gives all the same cross-block weights. All cross-block arc directions are fixed. The star identity now proves equality of the full table.

## Integer replay of the base witness

```js
const V=Array.from({length:21},(_,i)=>i);
const mul=(i,j)=>((i%7)+(1<<Math.floor(i/7))*(j%7))%7+
  7*((Math.floor(i/7)+Math.floor(j/7))%3);
const D=[1,2,3,8,9,10,11,12,13,14];
const A=V.map(i=>new Set(D.map(j=>mul(i,j))));
const arc=(i,j)=>A[i].has(j);
const ck=(p)=>{if(!p)throw Error("certificate");};
for(const i of V) for(const j of V) ck(i===j?!arc(i,j):arc(i,j)!==arc(j,i));
function signature(W,rev){
  const e=(i,j)=>rev?arc(j,i):arc(i,j);
  const d=new Map(W.map(i=>[i,W.filter(j=>e(i,j)).length]));
  return W.filter(i=>d.get(i)===3).sort((i,j)=>i-j)
    .map(i=>[i,W.filter(j=>e(i,j)).map(j=>d.get(j)).sort((a,b)=>a-b)]);
}
ck(JSON.stringify(signature(D,false))==="[[12,[3,4,5]],[14,[5,6,7]]]");
ck(JSON.stringify(signature(V.filter(i=>arc(i,0)),true))==="[[7,[5,6,7]],[15,[3,4,4]]]");
for(let i=1;i<21;i++){
  const M=new Set([0,i]);
  for(let change=true;change;){
    change=false;
    for(const u of V) if(!M.has(u)){
      let c=0; for(const v of M) c+=arc(u,v);
      if(c>0&&c<M.size){M.add(u);change=true;}
    }
  }
  ck(M.size===21);
}
```

The closure adds only vertices forced into any module containing the initial pair. By transitivity every pair translates to one containing 0. This certifies primeness without a graph-isomorphism library or a classification of small vertex-transitive tournaments. No minimality of order 21 is claimed.