# Four bits recover the unmarked type on split elliptic seven-torsion

[Weil's twelve-type census](https://github.com/eliottcassidy2000/math/blob/a271a4b47392e027e0997dce29de2b4af6bf6c45/research/weil-elliptic-split-seven-torsion-twelve-tournament-types.md) has ten distinct orientations sharing one ordinary automorphism tower. [The axis/wire concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/e2aca29cad82192101a3f7c6a7522e8505b3460e/abstract-concepts/elliptic-torsion-unmarked-tournament-axes-and-wire-cut.md) suggests dropping the coordinate names but keeping the directed triangle contraction.

For each oriented edge e=u→v let d(e) be the number of w with v→w→u. Let H_j be the number of oriented edges with d(e)=j divided by 147. The division is integral on this family: translations give 49 edges per difference and the CM rotation gives three distinct differences per orbit. The statistic requires no chosen origin or torsion-axis labels. Then
```
H_8 - 3 H_12 + H_14  (mod 16)
```
classifies all twelve types. Four bits are necessary for *any* fixed-length exact classification of twelve possible types. Three bins are necessary in the model where one first chooses a fixed subset of exact H_j bins (including arbitrary nonlinear processing). The complete list of separating triples is (8,12,14), (9,12,14), (11,12,13), (11,12,14), (12,13,14), (12,14,16). The fourth power sum sum_j H_j j^4 also separates all types, whereas powers 0–3 do not.

The count of directed triangles is 4900 in every case. Indeed regularity with outdegree 24 gives binom(49,3) minus 49 binom(24,2); the subtracted term counts transitive triples once, at their source. For a Cayley connection set S, d(0→u)=#{v in S : −u−v in S}, exactly the support size of a single slice of the restricted closure tensor. Summing these sizes over u in S gives 300 in every case. The basin of distinguishability comes from *how* that fixed mass is distributed. This is a finite exact output code, not an upper bound on Feng's distributed tensor wire cost or a Tate-conjecture implication.

## Replay table

Masks and orbit sizes use Weil's enumeration. The earlier proof identifies the monomial orbits with the abstract types. Independently, the separating invariant computed below certifies that distinct monomial orbits cannot merge under any relabeling; within an orbit the monomial action itself gives the isomorphism.

| mask | orbit size | H8 | H12 | H14 | 4-bit value | fourth moment |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 8 | 0 | 0 | 7 | 7 | 268928 |
| 2 | 8 | 1 | 3 | 4 | 12 | 219968 |
| 4 | 24 | 1 | 2 | 2 | 13 | 233650 |
| 5 | 24 | 1 | 3 | 2 | 10 | 222322 |
| 6 | 24 | 0 | 4 | 2 | 6 | 202978 |
| 7 | 24 | 1 | 3 | 1 | 9 | 235522 |
| 20 | 24 | 0 | 1 | 2 | 15 | 216036 |
| 21 | 24 | 0 | 1 | 1 | 14 | 215460 |
| 22 | 24 | 0 | 1 | 3 | 0 | 232212 |
| 23 | 24 | 1 | 0 | 3 | 4 | 233652 |
| 28 | 24 | 0 | 0 | 3 | 3 | 237108 |
| 29 | 24 | 0 | 3 | 1 | 8 | 214932 |

```js
function analyze(){
const k=(x,y)=>((x%7+7)%7)+7*((y%7+7)%7),x=i=>i%7,y=i=>i/7|0, neg=i=>k(-x(i),-y(i)),r=i=>k(2*x(i),4*y(i)),O=[],seen=new Set([0]);
for(let i=1;i<49;i++)if(!seen.has(i)){const a=[i,r(i),r(r(i))];O.push(a);a.forEach(j=>{seen.add(j);seen.add(neg(j))})}
const ss=Array.from({length:256},(_,m)=>O.flatMap((a,j)=>(m>>j&1)?a.map(neg):a).sort((a,b)=>a-b)),M=new Map(ss.map((a,i)=>[a.join(),i])), done=new Set(), out=[];
for(let m=0;m<256;m++)if(!done.has(m)){
let S=ss[m], H=new Set(S), Q=new Set();
for(let a=1;a<7;a++)for(let b=1;b<7;b++)for(let t=0;t<2;t++)Q.add(M.get(S.map(i=>t?k(a*y(i),b*x(i)):k(a*x(i),b*y(i))).sort((a,b)=>a-b).join()));
Q.forEach(i=>done.add(i)); const A=S.map(i=>S.map(j=>H.has(k(-x(i)-x(j),-y(i)-y(j)))?1:0));let d=A.map(l=>l.reduce((a,b)=>a+b,0));
const h=a=>a.reduce((acc,b)=>(acc[b]=(acc[b]??0)+1,acc),{});
let p=h(A.flatMap((row,i)=>A.slice(i+1).map(v=>row.reduce((s,e,j)=>s+e*v[j],0))));
out.push({m,n:Q.size,sum:d.reduce((a,b)=>a+b,0),d:h(d),p,loops:A.reduce((s,l,j)=>s+l[j],0)});
}
return out
}
const a=analyze();
if(a.length!==12 || a.reduce((s,o)=>s+o.n,0)!==256 || a.some(o=>o.sum!==300)) throw Error("orbit or triangle census");
const H=(o,j)=>(o.d[j]??0)/3;
const sep=L=>new Set(a.map(o=>L.map(j=>H(o,j)).join())).size===12;
const bins=Array.from({length:25},(_,j)=>j).filter(j=>new Set(a.map(o=>H(o,j))).size>1);
const win=[];
for(const i of bins) for(const j of bins) if(i<j){
 if(sep([i,j]))throw Error("two bins");
 for(const k of bins) if(j<k&&sep([i,j,k]))win.push([i,j,k]);
}
if(JSON.stringify(win)!=="[[8,12,14],[9,12,14],[11,12,13],[11,12,14],[12,13,14],[12,14,16]]") throw Error("bin census");
const mod16=n=>(n%16+16)%16;
if(new Set(a.map(o=>mod16(H(o,8)-3*H(o,12)+H(o,14)))).size!==12) throw Error("packed code");
for(let q=0;q<=4;q++){
 const n=new Set(a.map(o=>Object.entries(o.d).reduce((s,[j,m])=>s+m*j**q/3,0))).size;
 if((n===12)!==(q===4))throw Error("moment");
}
```
