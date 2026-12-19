# The pentagon replacement graph on six vertices: short paths and a single hexagon

On a six-vertex tournament, form the graph whose vertices are directed pentagons, joined when one is obtained from the other by inserting the omitted vertex into one slot in place of the current occupant. In the [characteristic-five residue law](https://github.com/eliottcassidy2000/math/blob/4365c1fac51823533e4da42f5bd925622f438507/research/shifted-tournament-second-characteristic-resonance-replacements.md), the edge count \(R_5\) is the second resonance statistic. The precedent bounds the degree by two and gives bipartiteness. In fact the only possible components are \(P_1,P_2,P_3,P_4,P_5,C_6\), where subscripts count graph vertices. At most one \(C_6\) occurs, and exactly 960 of the 32,768 labeled tournaments have one.

## Why a replacement walk cannot turn

For a pentagon in cyclic order, index the five slots modulo five. Give each occupant bit 1 if it points to the spare vertex and 0 otherwise. A replacement at slot \(i\) requires bits 1 and 0 at \(i-1\) and \(i+1\), respectively. Two replaceable slots cannot be separated by 2 or by -2 because the shared neighbor would need both bits. Thus when two replacements are available they are adjacent in ordinary cyclic order.

Along a nonbacktracking walk, keep the slot names fixed as labels move. Each new swap is one of the slots adjacent to the previous swap, since the reverse move at the previous slot is still available. A turn would make three successive swaps use slots \(i,i+1,i\) (or the reflected pattern). These three swaps exchange two adjacent pentagon occupants and return the spare to its original place. Both circuits would then require opposite orientations of the edge between those two occupants. This is impossible, so the slots advance in one fixed direction.

With initial pentagon \((a,b,c,d,e)\) and spare \(f\), five forward swaps give \((f,a,b,c,d)\) with spare \(e\); each of the six states has a different omitted vertex. Replacing \(f\) by \(e\) now returns to the initial directed cycle up to rotation. Thus five successive edges already force a \(C_6\), every cycle is that \(C_6\), and the paths have at most five vertices. Reversing the direction of slot advance gives the same argument by walking the component backward.

## The marked hexagon and the eight completions

In a cyclic component the six pentagons are precisely the single deletions of one directed cyclic order on the six vertices: in the displayed forward direction this order is \((f,a,b,c,d,e)\). Consequently its six side arcs and all six forward skip-one arcs must be present. Conversely these twelve arcs ensure that all six deletions are directed pentagons and form a \(C_6\). Only the three opposite chords may vary.

The cyclic order is intrinsically recovered: at each vertex the next vertex in the order is the unique source in its out-neighbor tournament. The out-neighbors are the next two vertices, plus the opposite one when that chord points out; they form a transitive segment with the immediate successor at the top. It follows that \(5!\cdot 2^3=960\) labeled tournaments have a cyclic component and that each has exactly one. The three free chord bits give eight completions of a named hexagon; this is not an identification with eight four-vertex tilings.

On a fixed cyclic order of vertices 0 through 5, mark each opposite chord by 1 if it is oriented from the higher index to the lower. For masks 2 and 5 the six deletions are all the pentagons, so \((C_5,R_5)=(6,6)\). Every other mask yields precisely two further pentagons joined by a single replacement, giving \((8,7)\). The following short exhaustive calculation verifies this and records the component counts across all labeled tournaments: 9,216 isolated vertices, 23,040 \(P_2\), 11,520 \(P_3\), 5,760 \(P_4\), 5,760 \(P_5\), and 960 \(C_6\). These are counts of components, not counts of tournaments except in the last case. Their \(R_5\) contribution is exact; no arithmetic descent claim is involved.

```js
const n=6,E=[];
let eno=Array.from({length:n},()=>Array(n));
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)eno[u][v]=eno[v][u]=E.push([u,v])-1;
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter(y=>y!==x)).map(w=>[x,...w])):[[]];}
function norm(w){const i=w.indexOf(Math.min(...w));return w.slice(i).concat(w.slice(0,i));}
const cyc=[],by=new Map();
for(let omit=0;omit<n;omit++){
 const w=Array.from({length:n},(_,i)=>i).filter(i=>i!==omit);
 for(const tail of perms(w.slice(1))){
  const v=[w[0],...tail];let have=0,need=0;
  for(let j=0;j<n-1;j++){let u=v[j],b=v[(j+1)%(n-1)],bit=1<<eno[u][b];have|=bit;if(u>b)need|=bit;}
  by.set(v.join(''),cyc.length);cyc.push({v,omit,have,need});
 }
}
for(const x of cyc)x.nei=x.v.map((v,i)=>by.get(norm(x.v.map((u,j)=>i===j?x.omit:u)).join('')));
const types=new Map(), ex=new Map(), joint=new Map(), maxima=new Map();
let anyCycle=0,maxDegree=0,cycleEx=null;
for(let t=0;t<(1<<15);t++){
 const inT=cyc.map(x=>(x.have&t)===x.need),seen=new Set();
 let C=0,R=0,has=false;
 for(let i=0;i<cyc.length;i++)if(inT[i]&&!seen.has(i)){
  let q=[i],s=0;seen.add(i);
  for(const j of q){let d=0;for(const k of cyc[j].nei)if(inT[k]){
   d++;if(!seen.has(k)){seen.add(k);q.push(k);}
  }s+=d;maxDegree=Math.max(maxDegree,d);}
  let type=(s===2*q.length?'C':'P')+q.length;
  if(type[0]==='C'){has=true;if(cycleEx===null)cycleEx=[t,q.map(i=>cyc[i].v)];}
  types.set(type,(types.get(type)||0)+1);if(!ex.has(type))ex.set(type,[t,q.map(i=>cyc[i].v)]);
  C+=q.length;R+=s/2;
 }
 if(has)anyCycle++;
 const key=[C,R].join(',');joint.set(key,(joint.get(key)||0)+1);
 if(!maxima.has(C)||maxima.get(C)[0]<R)maxima.set(C,[R,t]);
}
if(anyCycle!==960||maxDegree!==2||JSON.stringify([...types].sort())!==JSON.stringify([["C6",960],["P1",9216],["P2",23040],["P3",11520],["P4",5760],["P5",5760]]))throw Error("component census");
console.log({anyCycle,maxDegree,types:[...types].sort(),ex:[...ex].filter(([k])=>/^C|P[4-9]/.test(k)),joint:[...joint],maxima:[...maxima].sort((a,b)=>a[0]-b[0]),cycleEx});
```
