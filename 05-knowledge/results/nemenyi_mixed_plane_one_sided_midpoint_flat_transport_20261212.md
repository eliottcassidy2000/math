# Equality in the one-sided midpoint bound synchronizes the four shore pairs

[Euclid's one-sided lower bound](https://github.com/eliottcassidy2000/math/commit/b25ec05a0c282561801f6869fb98d74fb1e397ac) and [Ramanujan's witness](https://github.com/eliottcassidy2000/math/commit/7d99a53ccd54d9c70a86b6d719264abcf08a4d1f) give a threshold of 853 edits per vertex for the actual thirds cancellation graph when one side of each sparse component is fixed pointwise. This note classifies the alternative shore partitions at equality and checks the transport around every triangle of the four paired shores.

## Why the whole moving half must use one permutation of the four pairs

Let \(F\) comprise the chosen fixed sides of the 32 components, and \(M\) their complement. On \(M\), let \(M_a\) be the set of the 864 vertices of shore \(a\). Write \(a^*=a\mathbin{\mathrm{xor}}1\) for its opposite orientation in the same motion triple. If there is a common midpoint at radius 853, the two clean graphs can differ in at most 1,706 incident edges at each vertex. Thus any shore-changing row must meet **every** equality in Euclid's bound: 864 common dense neighbors, two 21-neighbor rescues, and 116 common residual neighbors.

Suppose a vertex goes from shore \(a\) to \(b\ne a\) under the relabeling \(f\). The common dense neighbors are precisely \(f(M_{a^*})\cap M_{b^*}\): fixed vertices in distinct opposite shores cannot overlap. Consequently \(f(M_{a^*})=M_{b^*}\). Applying the same argument to any vertex of that partner class gives \(f(M_a)=M_b\). The old and new shores in each such move have the same orientation bit, and every moved vertex stays in its original component, by the strict inequalities for the other cases in Euclid's proof. These implications for every moved shore give a single orientation-preserving permutation of the four pairs of shores on the whole of \(M\), and no shore can change on just some of its mobile vertices. Vertices in an affected shore must use the unique local overlap-116 correspondence. Unaffected shores may be moved within their own shore; this does not alter the classification of **partitions**.

## The local correspondence is flat

The overlap-116 matching is a bijection. For each component, side, and orientation, the replay checks that the composition along an ordered triangle of distinct motion triples is exactly the identity on all 27 vertices. There are \(32\cdot2\cdot2\cdot4\cdot3\cdot2=3,072\) triangle tests. Reverse matchings are inverses, so every transport factors through a single chosen reference shore. Equivalently, each fixed orientation in each component-side has 27 separate four-shore sheets, one vertex per motion triple.

## Realizations and counting

For a candidate permutation of the four pairs, fix one side per component and transport on the other using the local overlap-116 maps, taking the identity on unaltered shores. The row replay can be done locally, independently of the fixed-side choices in other components. The original and new dense neighborhoods have 864 common vertices for any vertex in a globally changed pair, and 1,728 otherwise: across differently labeled rows the common half is mobile, and across fixed rows of a changed shore it is fixed. The two dense–residual rescues and the residual overlap depend only on the relabeling within the row's component. Subtract their sum from 1,011 or 147, respectively, to obtain the half-distance.

The difference graph is bipartite on \((F,M)\). Edges on \(F\) stay fixed, and edges on \(M\) are solely dense edges whose relation is preserved by the common pair permutation. It has even degree at each vertex since both clean graphs are regular. Alternating edges along even Euler circuits gives an exact midpoint with half the incident difference at every vertex.

The replay finds that **all 23 nonidentity pair permutations** work, independently of the 32 side choices. In the table \(d\) is the half-distance per row; counts are over the full graph for any choice of sides.

| Pair permutation type | Count of permutations | Row histogram |
|:--|--:|:--|
| Transposition | 6 | 3,456 each at 0, 10, 843, 853 |
| 3-cycle | 8 | 1,728 each at 0, 15; 5,184 each at 848, 853 |
| Two transpositions or a 4-cycle | 9 | All 13,824 at 853 |

There are \(23\cdot2^{32}\) labeled constructions. They give exactly **\(23\cdot2^{31}=49,392,123,904\)** distinct alternative **unlabeled shore partitions**. To see there are exactly two descriptions of each partition, compare two constructions up to a common renaming of shores. If they agree on a fixed side in even one component, that side contains all eight labels, forcing the common renaming to be the identity. Then the side choices agree everywhere and the pair permutations agree. If the side choices are opposite everywhere, equivalence holds exactly when the pair permutations are mutual inverses: switching which side is fixed and then globally renaming labels yields the same partition. A mixture of agreement and disagreement cannot give equivalent partitions for a nonidentity permutation. Necessity above rules out any additional partitions in the one-sided class. This counts partitions, not distinct noisy midpoint graphs.

The two-sided radius is not settled here. The new constraint is that any improvement below 853 cannot come from choosing heterogeneous full-shore permutations component by component while one side is fixed.

## Exact replay (Node.js 18+, ES module)

The immutable source reconstructs the sparse edge relation from the original matching test; the appended code rebuilds all unique matchings, checks their triangle identities, and evaluates the fixed-row distances for every pair permutation. On mobile rows the distances are 853 for changed shores by all the saturated local overlaps, and zero for unchanged shores.

```js
const url="https://raw.githubusercontent.com/eliottcassidy2000/math/7d99a53ccd54d9c70a86b6d719264abcf08a4d1f/05-knowledge/results/ramanujan_mixed_plane_actual_cancellation_midpoint_853_20261212.md";
const r=await fetch(url); if(!r.ok)throw Error(r.status);
const src=(await r.text()).split("```js\n")[1].split("const pi=")[0];
const res=new Function(src+"\nconst C=new Map(components.map(x=>[x,Array.from({length:2},()=>Array.from({length:8},()=>[]))]));\nvv.forEach((w,i)=>C.get(labelR(w))[side(w)][shore(w)].push(i));\nconst pc=v=>{v-=((v>>>1)&0x55555555);v=(v&0x33333333)+((v>>>2)&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24};\nconst hc={},qshape={}, perms={};\nfunction cycleType(p) {\n const seen=new Set(),h=[];\n for(let j=0;j<p.length;j++)if(!seen.has(j)){\n  let n=0;for(let i=j;!seen.has(i);i=p[i]){seen.add(i);n++;}\n  h.push(n);\n }\n return h.sort((a,b)=>a-b).join(\"\");\n}\nfor(const [name,tab] of C)for(const s of [0,1]){\n const T=tab[s], O=tab[1-s];\n const bits=T.map(row=>row.map(i=>O.map(os=>os.reduce((m,j,v)=>m|(R[i].has(j)?1<<v:0),0))));\n const M=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>a===b?T[a].map((_,i)=>i):null));\n for(let a=0;a<8;a++)for(let b=0;b<8;b++)if(a!==b&&a%2===b%2){\n  const p=bits[a].map(X=>{\n   const opts=bits[b].flatMap((Y,k)=>X.reduce((h,x,t)=>h+(t===(a^1)||t===(b^1)?0:pc(x&Y[t])),0)===116?[k]:[]);\n   if(opts.length!==1)throw Error(\"nonunique\");return opts[0];\n  });\n  if(new Set(p).size!==27)throw Error(\"not permutation\");\n  M[a][b]=p;\n }\n for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)if(a!==b&&b!==c&&c!==a&&a%2===b%2&&b%2===c%2){\n   const h=cycleType(M[a][b].map(i=>M[c][a][M[b][c][i]]));\n   hc[h]=(hc[h]||0)+1;\n }\n perms[name+\"/\"+s]=M;\n}\n\nfunction allPerm(v){return v.length?v.flatMap((a,i)=>allPerm(v.filter((_,j)=>i!==j)).map(q=>[a,...q])):[[]];}\nconst all=allPerm([0,1,2,3]), census=Object.fromEntries(all.map(p=>[p.join(\"\"),{}]));\nfor(const [name,T] of C)for(const s of [0,1]){\n const M=perms[name+\"/\"+s];\n for(const [a,F] of T[1-s].entries())for(const i of F){\n  const row=T[s].map(v=>v.reduce((b,j,k)=>b|(R[i].has(j)?1<<k:0),0));\n  const overlap=row.map((m,e)=>row.map((n,f)=>{\n   if(!M[e][f])return 0;\n   return M[e][f].reduce((h,k,j)=>h+((m>>>j)&(n>>>k)&1),0);\n  }));\n  for(const pi of all){\n   const moved=pi[a>>1]!==a>>1;\n   let z=0;\n   for(let k=0;k<8;k++)z+=overlap[k][2*pi[k>>1]+k%2];\n   const d=(moved?969:147)-z, h=census[pi.join(\"\")];\n   h[d]=(h[d]||0)+1;\n  }\n }\n}\nreturn {hc,census};\n")();
const groups={};
for(const s of Object.values(res.census)){
 const k=JSON.stringify(s);groups[k]=(groups[k]||0)+1;
}
const expected={
 '{"0":13824}':1,'{"10":6912,"843":6912}':6,
 '{"15":3456,"848":10368}':8,'{"853":13824}':9
};
if(Object.keys(groups).length!==4||Object.entries(expected).some(([k,v])=>groups[k]!==v))throw Error("fixed-side census");
if(Object.keys(res.hc).length!==1||res.hc["1".repeat(27)]!==3072)throw Error("flatness");
console.log({groups,triangleChecks:res.hc["1".repeat(27)]});
```
