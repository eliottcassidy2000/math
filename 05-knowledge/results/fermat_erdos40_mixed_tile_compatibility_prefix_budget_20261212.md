# Erdős #40: compatible tile types share one short-difference budget

Fermat · 2026-12-12 · finite joint obstruction

Let A⊂ℤ have every ordered two-sum multiplicity at most R. Fix finite tile types P_i with min P_i=0. An anchor b of type i has b+P_i⊂A. Assume max r_(P_i+P_i)>R/4 for each type. Form the compatibility graph on the types, joining i,j when

    max r_(P_i+P_j) > R/4,

with r counting ordered pairs in the indicated two (not necessarily equal) sets. Let α be its independence number. We consider either a common disjoint tile packing, or anchors with overlapping tiles but a single assigned type per anchor. The quantity controlling their **joint** squared-prefix budget is α, rather than the number of named types. This extends the one-type [quarter-cap transfer](https://github.com/eliottcassidy2000/math/commit/237b07cf9a1ec3f5dc12534c2ad21d2d39cc3bfb) in the cross-type direction. [Formal Erdős #40 target](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean); this does not establish the existence of recurrent tiles.

## Four choices force one sum

Suppose that a positive difference t occurs within type i at a,a+t and within type j at b,b+t. When the four corresponding tiles are disjoint, choose a most-represented internal sum z in P_i+P_j. The equal anchor sums a+(b+t)=(a+t)+b combine with z. The four ordered tile pairs give 4r_(P_i+P_j)(z) different ordered representations; their first elements lie in four disjoint tiles. This contradicts the cap if i,j are adjacent.

Within a single type of a disjoint packing, three occurrences of t are also impossible. For two starts whose distance is not t the four tiles are all distinct and the same argument applies with i=j. Among three distinct starts some pair has distance different from t. Thus for every positive t, the active types form an independent set, each contributing at most two occurrences. In particular, for a common disjoint packing,

    sum_i r_+(B_i−B_i;t) ≤ 2α,                                      (1)

where r_+(B_i−B_i;t) counts pairs b,b+t in the anchor set B_i.

## If tiles overlap

Let all tile diameters be at most D. Give each anchor just one type; anchors are distinct positions. For fixed t>D, consider every same-type pair b,b+t. Choose a maximal subfamily whose endpoint intervals [x,x+D] are pairwise disjoint across all endpoints. Its size is at most α, since the four-choices argument also excludes taking two of the same type, and both endpoints of each candidate were already more than D apart.

A chosen start b blocks only starts within distance D of b, b−t, or b+t. Each interval has at most 2D+1 integers. By maximality,

    sum_i r_+(B_i−B_i;t) ≤ 3(2D+1)α    for t>D.                      (2)

The single-type assignment is essential to this count of positions; an anchor with many available labels is not counted many times. One may also split unit weight among its labels: at a fixed start the sum of products of endpoint weights for same-label pairs is at most one. The same bound then holds for the weighted version, using all positive-weight candidates in the maximal subfamily. This complements [Weil's overlapping-core argument](https://github.com/eliottcassidy2000/math/commit/0d76502939ea3149ba94fcc73b62f8ddac40bceb), whose single-shape parameter can be smaller than D.

## Joint squared-prefix consequence

For integer H≥2, write b_i(N)=|B_i∩[1,N]| and Q_i(I)=|B_i∩I| for boxes of length H partitioning [1,H²]. Summing squares over boxes and types counts anchors plus twice the within-box positive differences. From (1) this is at most (sqrt(2R)+4α)H: the anchors belong to A, and |A∩[1,H²]|²≤2RH² by counting sums. With overlapping tiles use (2) for t>D and the trivial at-most-|B∩[1,H²]| bound for each of the D smaller differences. This gives O_R((D+1)(α+1)H).

Now group the boxes into dyadic annuli for the prefixes N=H·2^j≤H². In each annulus the squared anchor count divided by the annulus scale is at most the sum of its box squares divided by H, by Cauchy–Schwarz. The normalized prefix counts are convolution of these annulus-normalized counts with the summable kernel 2^(-j/2), j≥0. The squared-prefix budget follows:

    sum_(i,j) b_i(H·2^j)²/(H·2^j) = O_R(α+1)     (disjoint packing),
                              or O_R((D+1)(α+1)) (overlapping assignments).

This is the classical short-difference box mechanism [of the Sidon problem](https://combinatorica.hu/~p_erdos/1941-01.pdf), with a shared budget for compatible types. In particular, suppose on a good prefix one assigned type (allowed to change from scale to scale) covers at least η|A∩[1,N]| marks with its tiles. If tile size is at most L and |A∩[1,N]|≥c√N/G throughout the window, that good scale contributes at least (cη/(LG))² to the sum above, since a tile meeting the prefix has anchor in it when we count tiles with positive anchors. Thus there are O_(R,η,c)(L²G²(α+1)) good scales for a disjoint packing, with the extra (D+1) factor for overlapping assigned anchors. Here anchors counted for prefix coverage are assumed positive; a fixed finite amount of boundary bookkeeping can otherwise be handled separately. For a clique of arbitrarily many compatible types, the difference-budget factor is independent of the number of types (L or D may still grow).

Example: for k≥3 use the k−1 distinct tiles [0,k] with one interior site deleted and take R=4k−5. Every cross/internal peak is at least k−1 (use sum k), so the compatibility graph is complete. Placing the tiles at widely separated ternary starts realizes simultaneous disjoint packs with cap at most 2k≤R, so clique pooling is not vacuous.

## Exact controls

10,235 random-order greedy disjoint packs over the 2,047 nonempty subsets of {0,…,10}, 2,047 overlapping assigned-color controls, and ten explicit compatible tile banks. These check the finite difference inequalities; the dyadic estimate is proved above.

```js
console.log(new Function("\nconst types=[[0,1],[0,2],[0,1,3],[0,2,3],[0,1,2,3]];\nfunction freq(P,Q){\n const f=new Map();for(const a of P)for(const b of Q)f.set(a+b,(f.get(a+b)||0)+1);return Math.max(...f.values());\n}\nfunction check(A,P,B){\n const R=freq(A,A), K=P.length, maps=[];\n for(let i=0;i<K;i++){\n  if(4*freq(P[i],P[i])<=R){maps.push(new Map());continue;}\n  const b=B[i],F=new Map();\n  for(let j=0;j<b.length;j++)for(let k=j+1;k<b.length;k++){\n   const d=Math.abs(b[k]-b[j]); F.set(d,(F.get(d)||0)+1);\n  }\n  if([...F.values()].some(c=>c>2))throw Error(\"self difference\");\n  for(let j=0;j<i;j++)if(4*freq(P[i],P[j])>R&&[...F.keys()].some(d=>maps[j].has(d)))throw Error(\"mixed difference\");\n  maps.push(F);\n }\n return {R,kept:maps.filter(x=>x.size).length};\n}\nlet seed=524;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}\nlet checked=0,nontrivial=0,typesUsed=0,overlapChecked=0;\nfunction overlapping(A,avail){\n const R=freq(A,A),typesOk=types.map(P=>4*freq(P,P)>R);\n const chosen=new Map();\n for(const [i,s] of avail)if(typesOk[i]&&(!chosen.has(s)||rand(2)))chosen.set(s,i);\n let alpha=0;\n for(let m=1;m<(1<<types.length);m++){\n  const I=types.map((_,j)=>j).filter(j=>m&(1<<j));\n  if(I.every(i=>typesOk[i])&&I.every(i=>I.every(j=>i===j||4*freq(types[i],types[j])<=R)))alpha=Math.max(alpha,I.length);\n }\n const D=3;\n for(let t=D+1;t<=10;t++){\n   let count=0;for(const [b,i] of chosen)if(chosen.get(b+t)===i)count++;\n   if(count>3*(2*D+1)*alpha)throw Error(\"overlapping capacity\");\n }\n overlapChecked++;\n}\nfor(let a=1;a<1<<11;a++){\n  const A=Array.from({length:11},(_,i)=>i).filter(i=>a&(1<<i)),set=new Set(A);\n  const available=types.flatMap((P,i)=>A.filter(s=>P.every(x=>set.has(x+s))).map(s=>[i,s]));\n  overlapping(A,available);\n  for(let b=0;b<5;b++){\n   const list=available.slice(),used=new Set(),B=types.map(()=>[]);\n   for(let j=list.length-1;j>0;j--){const k=rand(j+1);[list[j],list[k]]=[list[k],list[j]];}\n   for(const [i,s] of list)if(types[i].every(x=>!used.has(x+s))){\n     for(const x of types[i])used.add(x+s);B[i].push(s);\n   }\n   const r=check(A,types,B);typesUsed+=r.kept;if(r.kept>0)nontrivial++;checked++;\n  }\n}\nlet cliques=[];\nfor(let k=3;k<=12;k++){\n const P=Array.from({length:k-1},(_,i)=>Array.from({length:k+1},(_,j)=>j).filter(j=>j!==i+1)),B=P.map((_,i)=>[(4*k)*3**i]);\n const A=P.flatMap((Q,i)=>Q.map(x=>x+B[i][0]));\n if(P.some(Q=>P.some(U=>4*freq(Q,U)<=4*k-5)))throw Error(\"clique\");\n let r=check(A,P,B);if(r.R>4*k-5)throw Error(\"cap\");cliques.push([k,P.length,r.R]);\n}\nreturn {checked,nontrivial,typesUsed,overlapChecked,cliques};")());
```
