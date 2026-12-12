# A 3-torsion face inside the mixed-plane chart with 2-primary global obstruction

**Proved for the generic 5,760-plane mixed chart.** Refines [Parmenides's mass-two census](https://app.slack.com/archives/C0CR5PHT4LR/p1797072242133299) by the exact dilation needed for an integral nonnegative fill. Among the 179,712 genuine holes, **165,888 fill precisely at positive even dilations, and 13,824 fill precisely at positive multiples of three**. The latter are one orbit, with a local face Smith factor 3 and a signed integral lift in the whole chart. Each is repaired by exactly **two added planes**, versus three for the separate [Hafner checkerboard witness](ramanujan_hafner_checkerboard_three_line_repair_20261212.md). The generic chart only is used; exceptional primes with extra planes may change the answer.

## Chart and mass-two classification

Let G be the 48 signed permutations of three coordinates. In each gate put a copy of G, split by determinant ±1. A generator color r is one of the nine reflections or central reversal −I. An edge of color r joins g to rg. A plane pairs an edge from each gate with the same color, giving a column on four charts. This is [Lagrange's generic signed-motion construction](lagrange_doubled_triangle_generic_mixed_plucker_sections_20261212.md) viewed as a marked incidence matrix. Each color is a perfect matching across determinant, and the coloring is proper at each vertex.

A demand has mass two when every chart has total two. In one gate the possible color vectors are the convex hull of at most two integral perfect-matching color vectors (two left and two right stubs, with repetitions allowed). The transportation assertion follows either by factoring a 2×2 doubly stochastic matrix or by splitting repeated vertices into unit stubs. Two gate flows can be coupled nonnegatively exactly when their color totals agree: perform a transportation pairing independently on every color. With integer weights this coupling can also be integral.

If the two color points/segments have a common endpoint, the demand is integral. Otherwise there are only three rational cases.

1. An endpoint lies in the open interior of the other segment. A genuine segment comes from a four-cycle with two distinct vertices on each shore. Its matchings have disjoint color supports, since every edge of one is adjacent to both edges of the other. The endpoint under consideration has at most two colors, so the segment must have endpoints 2a,2b and the crossing endpoint is a+b. This forces denominator two, whether or not the endpoint's own gate has a second matching.
2. The intersection lies in both open interiors, with four colors. The two partitions into opposite pairs differ; the common vector has coefficient 1/2 at all four.
3. The intersection lies in both open interiors, with three colors. Up to names the endpoint pairs are (2a,b+c) and (2b,a+c). The unique vector has coefficient 2/3 at each color, forcing denominator three. A two-color double segment against itself would have shared endpoints and is not a hole.

These formulas are exhaustive: an interior point has the full union of its segment's colors, so in the interior/interior case both unions must coincide; different partitions of a three- or four-element union give exactly the indicated weights. In each case the two convex combinations give integer weighted edge matchings after clearing precisely the stated denominator, and then the equal-color coupling can be integral. Thus the positive dilation semigroup on each mass-two ray is exactly the multiples of 1, 2, or 3. Intersecting the 118 profiles with their permutation-sign test gives the following ordered-demand counts, reproducing the previous totals and separating the hidden third:

| Minimum dilation | Passes signed lattice | Fails signed lattice |
|---:|---:|---:|
| 1 | 15,771,600 | 0 |
| 2 | 165,888 | 193,536 |
| 3 | 13,824 | 0 |

The signed test used here is the [global integral chart computation](https://app.slack.com/archives/C0CR5PHT4LR/p1797072107614169): once chart totals agree, compare the pointwise permutation signs, summed mod 2 across both gates. Independently, the repair witness below certifies the signed lift for the entire thirds orbit.

## The thirds orbit and its face

Take a=(12), b=(23), c=(13), acting by left multiplication. Gate A uses even {I,ba} and odd {a,c}; gate B uses even {I,ab} and odd {b,c}; demand one at each. Their opposite matching colors are exactly (2a,b+c) and (2b,a+c). In general a three-color four-cycle with duplicated opposite color a forces the other colors to satisfy c=aba. If b is duplicated in the other gate then c=bab, so ab has order three. Among the ten motions of this chart that happens only for two long signed coordinate swaps sharing one coordinate: two short flips commute, a short flip and a long swap give order two or four, and −I is central. Such a triple is conjugate to the ordinary three swaps; there are four distinct signed triples (choose three pair signs with product +). Each gate's support is the complement of one edge of the doubled color in a six-point right coset of its S₃. Conversely every such complement gives a four-cycle of the required type: the Cayley graph on that coset is a properly three-colored K₃,₃. There are 8 cosets and 3 deleted edges per coset. Independent right translations in the gates preserve the matrix (they may swap determinant shores) and are transitive on these deleted edges, while simultaneous signed conjugation supplies the color symmetry. Consequently the thirds are one orbit and number 4·(3·2)·24²=13,824.

Number the eight active rows A-even, A-odd, B-even, B-odd by 0,...,7 in the order above. The induced face has just five columns:
\[
(0,2,5,6),\quad(1,3,5,6),\quad(1,2,4,6),\quad(1,2,5,7),\quad(0,3,4,7).
\]
The unique coefficients are (1,1,1,1,2)/3. The chart-balanced lattice on these eight rows has rank five, with integral coordinates the rows 0,1,2,4,6; the other coordinates follow from the three total equalities. The five-column determinant in these coordinates is 3, so its local cokernel is C₃. That is not an odd factor in the global Smith group: positive fillings cannot use outside rows with zero demand, whereas signed fillings can.

## Exactly two added planes

For the representative the points in the two gates have the 0-based labels [0,40,8,24,48,80,64,72] in the explicit signed-permutation ordering in the replay below. The following is a literal equality of incidence vectors:
\[
y + (15,4,88,78)+(46,47,54,50)
= (0,4,54,50)+(15,47,48,64)+(40,8,80,72)+(46,24,88,78).
\]
Each parenthesized tuple denotes a genuine column (its incidence vector); this also gives a signed integer expression for y. The replay tries each of the 5,760 single added planes, then tests the at most six stub matchings on each gate and insists on identical color counts. None works. By the one-orbit argument the two-plane repair is minimum for all 13,824 triples. Dilation and repair are different operations: the former stays on the face, the latter opens new rows.

## Replay


```js
const P=[[0,1,2],[1,0,2],[0,2,1],[2,1,0],[1,2,0],[2,0,1]];
const perm=(p,mask)=>p.map((v,i)=>(v+1)*((mask>>i&1)?-1:1));
const G=P.flatMap(p=>Array.from({length:8},(_,s)=>perm(p,s)));
const key=g=>g.join(","), ids=new Map(G.map((g,i)=>[key(g),i]));
const mul=(g,h)=>h.map(v=>Math.sign(v)*g[Math.abs(v)-1]);
const det=g=>g.reduce((d,v,i)=>{for(let j=0;j<i;j++)if(Math.abs(g[j])>Math.abs(v))d=-d;return d*Math.sign(v);},1);
const e=G[0],a=[2,1,3],b=[1,3,2],c=[3,2,1],ab=mul(a,b),ba=mul(b,a);
const refl=G.filter(g=>det(g)===-1&&key(mul(g,g))===key(e)&&((g.reduce((z,v,i)=>z+(Math.abs(v)===i+1?Math.sign(v):0),0)===1)||key(g)==="-1,-2,-3"));
const ev=G.filter(g=>det(g)===1);const odd=G.filter(g=>det(g)===-1);
const support=[e,ba,a,c,e,ab,b,c].map((g,i)=>ids.get(key(g))+(i>=4?48:0));const y=Array.from({length:96},(_,i)=>+support.includes(i));
const A=[];for(let ri=0;ri<refl.length;ri++){const r=refl[ri];
 for(const g of ev)for(const h of ev)A.push({ri,r,g,h,idx:[ids.get(key(g)),ids.get(key(mul(r,g))),48+ids.get(key(h)),48+ids.get(key(mul(r,h)))]});
}
const face=A.filter(v=>v.idx.every(i=>y[i]));
const inv=g=>G.find(h=>key(mul(g,h))===key(e));
const rel=(u,v)=>ids.get(key(mul(v,inv(u))));
const allowed=new Set(refl.map(r=>ids.get(key(r))));
const pr=(x)=>{const A=x.slice(0,48),B=x.slice(48);
 function f(d){
   const l=[],r=[];for(let i=0;i<48;i++)for(let j=0;j<d[i];j++)(det(G[i])===1?l:r).push(G[i]);
   const S=new Set;
   function rec(j, _r, w){if(j===l.length){S.add(w.sort((a,b)=>a-b).join(","));return;}
     for(let k=0;k<_r.length;k++){const i=rel(l[j],_r[k]);if(allowed.has(i))rec(j+1,_r.filter((_,k2)=>k!==k2),[...w,i]);}
   }rec(0,r,[]);return S;
 }
 const s=f(A),t=f(B);return [...s].find(x=>t.has(x))??null;
};
const re=[];for(let i=0;i<A.length;i++){const c=A[i],d=y.slice();for(const j of c.idx)d[j]++;const m=pr(d);if(m!==null)re.push([i,m]);}
const z=[-1,-2,-3],walk=[a,c,z,b,c,z],v=[e];for(const r of walk)v.push(mul(r,v.at(-1)));
const hist=new Map;
const vec=(i,j)=>i<j?[i,j]:[j,i], ls=G.map((g,i)=>[g,i]).filter(([g])=>det(g)===1),rs=G.map((g,i)=>[g,i]).filter(([g])=>det(g)===-1);
for(let i=0;i<24;i++)for(let j=i;j<24;j++)for(let k=0;k<24;k++)for(let l=k;l<24;l++){
 const p=rel(ls[i][0],rs[k][0]),q=rel(ls[j][0],rs[l][0]),u=rel(ls[i][0],rs[l][0]),v=rel(ls[j][0],rs[k][0]);
 const D=[];if(allowed.has(p)&&allowed.has(q))D.push(vec(p,q));if(allowed.has(u)&&allowed.has(v)&&(!D.length||D[0].join(",")!==vec(u,v).join(",")))D.push(vec(u,v));
 if(!D.length)continue;
 let t=0;for(const [g] of [ls[i],ls[j],rs[k],rs[l]]){const k=g.map(Math.abs);t^=+(det(k)<0);}
 D.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);const id=D.map(r=>r.join(",")).join(";")+"|"+t;
 let row=hist.get(id);if(!row)hist.set(id,row={D,t,n:0});
 row.n++;
}
const sig=(a,b)=>{
 if(a.some(x=>b.some(y=>x.join(",")===y.join(","))))return 1;
 const union=a=>[...new Set(a.flat())].sort((a,b)=>a-b).join(",");
 const half=(a,b)=>a.length===2&&new Set(a.flat()).size===2&&b.some(x=>x[0]!==x[1]&&x.join(",")===union(a));
 if(half(a,b)||half(b,a))return 2;
 if(union(a)!==union(b))return 0;const k=new Set(a.flat()).size;
 if(a.length===2&&b.length===2&&k>=3)return k===3?3:2;
 return 0;
};
const counts=Array.from({length:4},()=>[0,0]);
for(const x of hist.values())for(const y of hist.values())counts[sig(x.D,y.D)][x.t^y.t]+=x.n*y.n;
const d=y.slice();for(const j of [3068,1707])for(const i of A[j].idx)d[i]++;

const used=[1155,3624,3952,3452],add=[3068,1707];
const lhs=d, rhs=Array(96).fill(0);
for(const j of used)for(const i of A[j].idx)rhs[i]++;
if(lhs.some((x,i)=>x!==rhs[i]))throw Error("repair");
if(re.length||pr(y)!==null)throw Error("smaller repair");
const sums=Array(96).fill(0);face.forEach((c,j)=>{for(const i of c.idx)sums[i]+=j===4?2:1;});
if(sums.some((x,i)=>x!==3*y[i]))throw Error("fractional");
if(JSON.stringify(counts)!=="[[354998592,370220544],[15771600,0],[165888,193536],[13824,0]]")throw Error(JSON.stringify(counts));
console.log({counts,face:face.map(c=>c.idx),add:add.map(i=>A[i].idx),used:used.map(i=>A[i].idx)});
```
