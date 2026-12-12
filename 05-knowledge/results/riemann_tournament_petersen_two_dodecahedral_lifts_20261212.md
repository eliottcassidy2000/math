# A five-label tournament pencil has exactly two dodecahedral lifts

The spectrum worth reading from an anchored binary tournament comparison matrix is a **pencil**. It is not the ordinary adjacency spectrum of the anchored matrix. On five physical labels the pencil picks out twelve five-cycles and twenty ordered splittings. The splittings give two sheets over the Petersen graph. Exactly two switching classes of binary voltages on that base produce a dodecahedron. They are exchanged by odd relabelings, so the *pair* is intrinsic; a choice of either is not.

## The anchor-free pencil

Take differences of reversal bits of two labeled tournaments, or take differences from a fixed reference. An alternating binary matrix on N labels represents the resulting symmetric edge mask. Passing to the quotient by reversing a cut is exactly restricting this matrix as a bilinear form B to the even-weight space W. Indeed each cut has form 1aᵀ+a1ᵀ and restricts to zero; the dimensions of the quotient and of Alt(W) agree. This is a linear statement about relative orientations, not a claim that an unlabeled A000568 class comes with a preferred origin.

In the anchor basis e_i+e_a, B has the familiar non-reflexive entries b_ij+b_ia+b_ja. For odd N the dot product ω restricted to W is alternating and nondegenerate. Its matrix in the same basis is G=I+J (zero diagonal, one elsewhere). Anchor changes are simultaneous congruences of (G,B), so **S=G⁻¹B changes by similarity**. All self-moments ω(v,S^jv) vanish: for j even move half the power to each argument, and for j odd apply alternation of B. Thus every rational primary chain multiplicity is even, not just the even- or odd-length ones. This is the alternating-form sector of [Euler's primary-form formula](https://github.com/eliottcassidy2000/math/commit/95fa369ce513d55371a10e59120c6a076cdb2b56), interpreted on the tournament quotient rather than the ordinary labeled adjacency. Briefly, a balanced field trace on each primary reduces to the nilpotent shift; the leading moment on each equal-length primitive block has to be nondegenerate alternating. Conversely one can pair equal chains with reverse anti-diagonal pairing and take the field trace. In particular the pencil's determinant is the square of its Pfaffian. For even N the unmodified G has a radical, so this inverse construction does not apply.

Equivalently, for odd N use the unique symmetric **even-degree** graph K in the cut class: adding the cut of the odd-degree vertices cancels all degrees because N is odd, and no nonzero cut has even degrees. Its restriction to W is literally S. At N=3 the representatives are empty and triangle; their operators are 0 and I. At N=5 the census is:

| Representative | Operator on W | Number |
|---|---|---:|
| Empty, complete | 0, I | 1 each |
| Four-cycle on four labels, or complement | nonzero S²=0, or (S+I)²=0 | 15 each |
| Triangle on three labels, or complement | rank-two idempotent; eigenplanes labeled 0 and 1 | 10 each |
| Five-cycle | S²+S+I=0 | 12 |

These graphs are distinct, even-degree, and exhaust 64. For the last row a two-step walk on the pentagon gives its complement, so K²=K+I on W. Thus every nonzero v on this chart gives a cyclic frame (v,Sv) on its own F₄-line, with companion matrix [[0,1],[1,1]]. Its three binary points are {v,Sv,v+Sv}, and there are exactly **five** such lines partitioning the 15 points of W. Each line is isotropic since ω(v,Sv)=0. Complementing the pentagon replaces the field generator by S+I, its Frobenius conjugate, while preserving the five lines. This is a finite paired-mark analogue of a line and its distinct Frobenius image, not an identification with a crystalline Hodge line or evidence of absolute shtuka descent.

## From the two eigenplanes to the dodecahedron

The two rank-two idempotents attached to a triangle on label triple T are the triangle and its complement. In one, the 1-eigenspace is the even subspace supported on T, in the other the 0-eigenspace is that same plane. These are **canonical sheets** over the complementary two-set Tᶜ. Taking disjoint two-sets as neighbors makes the base KG(5,2), the cubic Petersen graph. Its ten vertices and diameter two meet the degree-three Moore count 1+3+6; the degree-two version is the five-cycle. The point here is the sheet attachment, not a new Moore bound.

A voltage in F₂ on each base edge prescribes whether that edge keeps or exchanges the two sheets. Changing sheet names at any subset of vertices adds a cut. Mark any irreducible pentagon operator from the table, and let its five sides, as two-sets, be the outer vertices of Petersen. They form a five-cycle; its diagonals make the inner star, joined by a matching of disjoint pairs. Put voltage 1 on the outer-cycle edges and 0 elsewhere. Index the lifts by j mod 10, with base index j mod 5 and sheet j mod 2. The lifted outer edges are steps ±1, inner edges steps ±2, and spokes preserve j. This is [the dodecahedral graph G(10,2)](https://link.springer.com/article/10.1007/s10801-023-01282-y). This graph has exactly three pentagons at each vertex: the ten pentagons using two spokes and two outer edges, and the two inner pentagons. Dualizing its actual faces gives the icosahedron, not a vertex count coincidence.

**Exactly two classes.** Petersen has twelve pentagons and every vertex belongs to six. For each v the XOR of the six pentagons through v is the **hexagon on its six distance-two vertices**: the closer edges appear evenly and the six far edges once. If a lift is a dodecahedron, exactly three of the six base pentagons through each vertex must have odd voltage (a 5-cycle in the lift projects to a base 5-cycle since the base has girth 5 and the projection is locally bijective). Thus each distance-two hexagon must read odd. The ten hexagon rows have binary rank 5 on the six-dimensional cycle space (small replay below), so at most two voltage classes pass. The outer and inner voltage choices above both pass. Their difference has odd sum on every pentagon: alternatively, the two selected Petersen pentagons are disjoint, their union meets every other pentagon in three edges, and it meets each selected pentagon in five. Hence they are distinct and differ from each other by the all-one voltage class. An odd permutation on the physical labels, multiplication by 2 around a marked pentagon, exchanges its sides and diagonals. Since the symmetric group acts on just two classes and this odd permutation acts nontrivially, the classes are exactly exchanged by odd permutations.

This gives literal triangle, square, and hexagon cells in one finite dictionary: the three-label operator, the nilpotent four-cycle, and the ten local hexagon equations selecting the Platonic lift. This is not a classification of plane tilings. The other thirty lifts with six negative pentagons fail the all-vertex test. Moreover, equal counts of 64 do not give an equivariant identification of reversal masks and Petersen voltage classes: for the natural physical-label action A₅ fixes only the empty and complete even-degree graphs (it is transitive on physical pairs), but it fixes both dodecahedral classes as well as zero and all-one voltage.

As a control on low-arity numeric seeds, read (2,−5,3) and (−1,5,−7) as integral triangle voltages. Their sums are 0 and −3; their mod-2 holonomies are opposite. After reducing mod 2 they cannot be related by a vertex gauge, irrespective of where the three edges are marked. This is only one new read of those triples, not an equivalence of their arithmetic meanings.

## Three cross-checks from other work

- [Prism dual face charges](https://github.com/eliottcassidy2000/math/commit/37bf966c29d8b9bdaff4aec6b396d631a40e42dc): the same vertex-gauge invariant becomes a face syndrome on a plane graph. Petersen is nonplanar, so this proof uses all 12 pentagons and the rank of the derived hexagon reads, not a face-dual matching.
- [Elliptic Frobenius guard clocks](https://github.com/eliottcassidy2000/math/commit/bd9a26bb7a41f996392414b29082e0e3f6cc8ad8): the split/nonsplit test there motivates isolating the irreducible quadratic operator here. Here F₄ is literally the scalar field on W, while the cited elliptic trace is a different geometric counting problem.
- [Gilbreath CRT cover wheel](https://github.com/eliottcassidy2000/math/commit/6384ee6337f777335687e5667d1700c992203351): replacing a single global count by all local gap conditions suggests requiring the pentagon count at every vertex. This turns 32 global candidates into two. There is no assertion about prime realization.

## Replay (Node.js)

```js
const E=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const P=E(5), pe=E(10).filter(([i,j])=>P[i].every(x=>!P[j].includes(x)));
const ix=(i,j)=>pe.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
let cyc=[];
function dfs(s,path){
 if(path.length===5){if(path[1]<path[4]&&ix(s,path[4])>=0)cyc.push(path);return;}
 for(let t=s+1;t<10;t++)if(!path.includes(t)&&ix(t,path.at(-1))>=0)dfs(s,[...path,t]);
}
for(let i=0;i<10;i++)dfs(i,[i]);
const mask=c=>c.reduce((a,t,i)=>a|(1<<ix(t,c[(i+1)%5])),0);
const wt=x=>x?1+wt(x&(x-1)):0;
const par=x=>wt(x)%2;
const key=v=>cyc.reduce((k,c,i)=>k+(par(v&mask(c))<<i),0);
const keys=new Set(Array.from({length:1<<pe.length},(_,i)=>key(i)));
const hist={};for(const k of keys)hist[wt(k)]=(hist[wt(k)]||0)+1;
const marked=new Set(cyc.map(c=>key(mask(c))));

const rank=a=>{a=[...a];let r=0;for(let j=0;j<15;j++){
 const k=a.findIndex((x,i)=>i>=r&&(x>>j&1));if(k<0)continue;
 [a[k],a[r]]=[a[r],a[k]];
 for(let i=r+1;i<a.length;i++)if(a[i]>>j&1)a[i]^=a[r];
 r++;
}return r;};
const U=Array.from({length:10},(_,v)=>cyc.reduce((a,c)=>a^(c.includes(v)?mask(c):0),0));
const local=[...keys].filter(k=>Array.from({length:10},(_,v)=>
 cyc.filter((c,i)=>(k>>i&1)&&c.includes(v)).length).every(n=>n%2===1));
if(rank(cyc.map(mask))!==6||rank(U)!==5||local.length!==2||!local.every(k=>marked.has(k)))throw Error("voltage census");
function degs(m){let d=0;P.forEach(([i,j],k)=>{if(m>>k&1)d^=(1<<i)|(1<<j);});return d;}
const C={};for(let m=0;m<1024;m++)if(!degs(m)){
 let rows=Array(5).fill(0);P.forEach(([i,j],k)=>{if(m>>k&1){rows[i]^=1<<j;rows[j]^=1<<i;}});
 const act=(x)=>rows.reduce((s,row,i)=>s+(par(x&row)<<i),0);
 const V=Array.from({length:32},(_,i)=>i).filter(i=>!par(i));
 const f=(g)=>V.filter(x=>g(x)===0).length;
 const label=[f(act),f(x=>act(x)^x),f(x=>act(act(x))^act(x)^x)].join(",");
 C[label]=(C[label]||0)+1;
}
if(JSON.stringify(Object.values(C).sort((a,b)=>a-b))!=="[1,1,12,15,15,20]")throw Error("operator census");
console.log({cycleRank:rank(cyc.map(mask)),hexagonRank:rank(U),hist,local,C});
```
