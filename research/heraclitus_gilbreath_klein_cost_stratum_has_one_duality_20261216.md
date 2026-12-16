# The cheapest Gilbreath Klein stratum has one duality, but its full cost coloring is rigid

Extend the [35-word Klein dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/a51809a010cb91f2c137ef0618627416fe73ff5d/abstract-concepts/gilbreath-seven-word-klein-quadric-and-steiner-35.md), not the prime-wall problem. Four failures and three passes give 35 optimized synthetic half-guard words. Their ten cheapest projective lines miss one point-star and one plane, with the point off the plane. Those two exceptional objects are canonical for the cheapest stratum. Use the plane as infinity and the point as the affine origin.

**The cheapest set has only the identity and one duality as projective incidence symmetries.** That duality is time reversal in the seven-position word. The full cost coloring has **no nonidentity incidence symmetry**.

## The marked affine graph

There are seven affine points other than the origin. A cheapest line neither lies at infinity nor passes through the origin, so it is an edge of the complete graph on those seven points. The replay below enumerates the seven point-stars via their pass triples, taking the parity-zero exceptional generator as the origin; choosing the opposite convention is the dual version of the same result. The entries are optimized excess over the four-failure baseline, and a dash is below the diagonal.

| point | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | – | 0 | 0 | 2 | 3 | 2 | 0 |
| 1 | – | – | 3 | 0 | 0 | 0 | 4 |
| 2 | – | – | – | 3 | 2 | 3 | 0 |
| 3 | – | – | – | – | 2 | 0 | 4 |
| 4 | – | – | – | – | – | 2 | 0 |
| 5 | – | – | – | – | – | – | 0 |
| 6 | – | – | – | – | – | – | – |

Taking only cost-zero edges gives degrees (3,4,2,2,2,3,4). The degree-four vertices are 1 and 6. If both are fixed, the three degree-two vertices are distinguished by their neighbors in this pair (only 6, only 1, and both), and the degree-three vertices are distinguished by their distinct degree-two neighbors. Thus a graph automorphism fixing the degree-four pair pointwise is trivial. Swapping the pair forces the permutation (0 5)(1 6)(2 3), with 4 fixed. This is indeed a graph automorphism; it does **not** preserve the affine costs (edge 04 costs 3 and edge 54 costs 2).

A projective collineation preserving the cheapest set fixes the exceptional star and plane separately, hence is an affine linear map fixing the origin. It would have to induce the nontrivial graph permutation just listed or be the identity. The listed permutation has only one fixed nonzero point but interchanges three pairs. Such a permutation cannot be a linear involution of the three-dimensional vector space over F₂: the image of L−I is contained in its kernel, forcing a fixed space of dimension at least two. Consequently the cheapest set has **no nontrivial collineation**.

## Reversal survives only in the minimum stratum

A cheapest word is characterized by having all failure runs even (the [ordering envelope](https://github.com/eliottcassidy2000/math/blob/dcf205b741623e4522b7c52196efda53bcca162b/research/gauss-gilbreath-half-guard-sharp-pattern-count-envelope.md)), so reversal preserves this set. Reversal exchanges the two exceptional generators, also directly checked by the mask replay. The eight-point Klein action preserves quadric incidence, and exchange of the families makes this reversal a projective correlation. Any further correlation preserving the cheapest set would compose with reversal to give a nonidentity collineation, already ruled out. Reversal changes the cost at eight of the 35 addresses (four unordered pairs), so the full cost coloring is rigid under both sorts of projective incidence map.

This distinguishes a minimum-only geometric read from a colored chronological read. It does not assign a symmetry or rigidity statement to an arbitrary Steiner triple system, and has no consequence yet for consecutive primes.

## Exact replay (JavaScript)

```js
const T={A:[["B",0],["C",2]],B:[["B",0],["D",3]],C:[["A",0],["A",0]],D:[["E",0],["A",-1]],E:[["B",0],["E",1]]};
const A=[1,2,4,3,6,7,5], line=[], h={};
for(let m=0;m<128;m++)if(m.toString(2).replace(/0/g,"").length===3){
 let x=0,s="A",M=0;
 for(let i=0;i<7;i++){const P=(m>>i)&1;if(P)x^=A[i];const [t,k]=T[s][1-P];s=t;M+=k;}
 h[m]=M-4;if(!x)line.push(m);
}
const systems=new Map;
function rec(p,r){if(r.length){for(const j of r)rec([...p,j],r.filter(x=>x!==j));return;}
 const L=line.map(m=>p.reduce((a,j,i)=>a|((m>>i&1)<<j),0)).sort((x,y)=>x-y);
 const key=L.join();let parity=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)parity^=Number(p[i]>p[j]);
 if(systems.has(key)&&systems.get(key).parity!==parity)throw Error('parity');
 systems.set(key,{L,parity});
}rec([],Array.from({length:7},(_,i)=>i));

const empty=[...systems.values()].filter(({L})=>L.every(m=>h[m]!==0));
const [O,I]=[0,1].map(p=>empty.find(x=>x.parity===p));
const meet=(A,B)=>A.filter(m=>B.includes(m)).length;
const S=[...systems.values()].filter(x=>x.parity===0&&x!==O&&meet(x.L,I.L)===0)
 .sort((a,b)=>a.L[0]-b.L[0]||a.L.join().localeCompare(b.L.join()));
if(S.length!==7)throw Error("affine points");
let E=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 const L=S[i].L.filter(m=>S[j].L.includes(m));
 if(L.length!==1||I.L.includes(L[0])||O.L.includes(L[0]))throw Error("line");
 E.push([i,j,h[L[0]]]);
}
if(E.map(x=>x[2]).join()!=="0,0,2,3,2,0,3,0,0,0,4,3,2,3,0,2,0,4,2,0,0")
 throw Error("affine costs");
function rev(m){let r=0;for(let i=0;i<7;i++)r|=(m>>i&1)<<(6-i);return r;}
if(O.L.map(rev).sort((a,b)=>a-b).join()!==I.L.join())throw Error("duality");
if(Object.keys(h).filter(m=>h[m]!==h[rev(+m)]).length!==8)throw Error("cost reversal");

```
