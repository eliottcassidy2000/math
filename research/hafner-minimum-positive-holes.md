# The 1,750 minimum positive holes in the Hafner triangle chart

In [Riemann's 150-witness chart](https://github.com/eliottcassidy2000/math/commit/41b2b2931704f6cb79c02040ff1be0f251e5bd0e), a line has one point in each of three parts of size 50. Equal totals suffice for a **signed** integer filling. For nonnegative fillings, the first holes occur at mass **2**, and there are exactly **1,750**. Each is filled on doubling, but none is repaired by adjoining any one retained line. This is the 150-object chart, not the earlier 525-object switch chart.

## The six-point obstruction

Represent the lines by a partial matrix F, with row in chart A, column in B, and entry in C. No pair of points determines more than one line, so there is no repeated symbol within a row or column. A hole means an integer demand with a fractional nonnegative lift but no integer nonnegative lift. Mass is the total in each part.

At mass one an integer demand in the fractional cone is a line. At mass two, if a part repeats a point, the remaining two parts give a bipartite integral transportation problem: with two singletons on each side, the fractional 2×2 table has a perfect matching (and if a side repeats, the conclusion is immediate). Thus a hole has two distinct points in each part. No coordinate can have degree one in the positive support of a fractional filling: its unique incident edge would carry weight one, leaving an integrally fillable mass-one demand. In particular every row and column in the two-by-two restriction must meet at least two positive edges. There are at most four edges, so all four positions are used. The no-repeat rule forces the checkerboard x,y / y,x on the two demanded symbols. Conversely the checkerboard has a half-unit lift on each of its four edges, but either row-to-column perfect matching uses the same symbol twice. This proves the classification and the doubling statement, with no reliance on search for the general argument.

## Exact census and the first repair test

Enumerating all equal-symbol opposite corners and checking the other diagonal produces 1,750 checkerboards without repetition. Each retained line lies in exactly four. In each chart, the two points of a hole are adjacent in Hafner's graph: neighboring physical vertices, or disjoint cocliques in the same family. Every one of the 175 internal edges of each chart occurs in ten holes. All eight possible triples of a support are triangles in the witness-overlap graph; the four unretained triples from each support give 7,000 distinct overlap triangles. This marks a specific subset of the 38,500 unretained overlap triangles.

To decide whether adjoining a line repairs a hole, append its three coordinates to the three demand lists; keep multiplicity when a coordinate repeats. Every candidate integer filling is a permutation pairing the length-three row and column lists whose three matrix entries equal the demanded symbol multiset. The exact test finds no repair in all 1,750² hole–line pairs. No statement is made here about repair by two or more lines or about larger holes.

## Three archive connections

- [Switch-chart order-two hole](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323): the different 525-object chart has a mass-14 order-two example. Passing to the witness chart gives a mass-two obstruction with a complete two-by-two decoder; the two margins are not interchangeable.
- [Fermat Tate skew towers](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c): finite compatible line counts are not enough for a coherent marked tower. Here a concrete finite analogue is testable: all pair projections of an octahedron are legal, yet its unit margins do not lift positively until doubled. This is not an absolute shtuka.
- [Gilbreath gap-16 finite prime wheel](https://github.com/eliottcassidy2000/math/commit/a6427bbac7d3d8c36958aaf1cdd232e9266ec6f0): the two residue-admissible templates are only candidates until common starts are tested. The corresponding cheap test here is the two diagonal symbol reads, which rule out every integral match even though all pair overlaps occur.

## Standalone exact replay (JavaScript)

Use the pentagon–pentagram coordinates from the [Hafner paper](https://www.math.auckland.ac.nz/~hafner/his.pdf). Generate the two size-50 coclique families by bipartitioning the graph that identifies identical physical-neighbor triples; these are exactly the witness families in the linked construction. The code independently enumerates the 100 maximum cocliques and the 1,750 lines.

```js
const H=Array.from({length:50},(_,v)=>{
 const t=v>=25?25:0, i=Math.floor((v-t)/5),j=(v-t)%5, d=t?2:1;
 return [t+5*i+(j+d)%5,t+5*i+(j+5-d)%5,...Array.from({length:5},(_,k)=>t?5*k+(j+25-k*i)%5:25+5*k+(j+k*i)%5)];
});
const bv=H.map((_,i)=>1n<<BigInt(i)), invb=new Map(bv.map((b,i)=>[b,i]));
const cl=H.map((row,i)=>bv.reduce((s,b,j)=>i===j||row.includes(j)?s:s|b,0n)), coc=[];
function visit(P,Q){
 if(Q.length===15){coc.push(Q.slice());return;}
 const order=[],bound=[];let left=P;
 for(let c=1;left;c++){let M=left;while(M){const x=M&-M,i=invb.get(x);order.push(i);bound.push(c);left^=x;M&=~(x|cl[i]);}}
 for(let j=order.length-1;j>=0;j--){if(Q.length+bound[j]<15)return;const i=order[j];Q.push(i);visit(P&cl[i],Q);Q.pop();P^=bv[i];}
}
visit((1n<<50n)-1n,[]);
if(coc.length!==100)throw Error("cocliques");
const groups=Array.from({length:50},(_,i)=>new Map());
for(const [a,S] of coc.entries())for(let i=0;i<50;i++)if(!S.includes(i)){
 const k=H[i].filter(v=>S.includes(v)).sort((a,b)=>a-b).join();
 if(!groups[i].has(k))groups[i].set(k,[]);groups[i].get(k).push(a);
}
const G=coc.map(()=>new Set());
for(const M of groups)for(const z of M.values()){if(z.length!==2)throw Error("pair");const [a,b]=z;G[a].add(b);G[b].add(a);}
const color=Array(100).fill(-1),q=[0];color[0]=0;
for(const a of q)for(const b of G[a])if(color[b]<0){color[b]=1-color[a];q.push(b);}else if(color[a]===color[b])throw Error("color");
if(q.length!==100||color.filter(c=>c===0).length!==50)throw Error("chart");
const L=groups.flatMap((M,i)=>[...M.values()].map(([a,b])=>[i,50+(color[a]?b:a),50+(color[a]?a:b)]));
if(L.length!==1750)throw Error("lines");
const F=Array.from({length:150},()=>Array(150).fill(-1));
for(const t of L)for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b){if(F[t[a]][t[b]]>=0)throw Error("pair repeated");F[t[a]][t[b]]=t[3-a-b];}
const X=[];const inc=new Map(L.map(t=>[t.join(),0]));
for(const [i,a] of L.entries())for(let j=0;j<i;j++){const b=L[j];if(a[0]===b[0]||a[1]===b[1]||a[2]!==b[2])continue;const c=F[a[0]][b[1]],d=F[b[0]][a[1]];
if(c===d&&c>a[2]){X.push([a,b,c]);for(const t of [a,b,[a[0],b[1],c],[b[0],a[1],c]])inc.set(t.join(),inc.get(t.join())+1);}}
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const hist={}, byShared=[0,0,0,0], rc=[];
for(const [a,b,c] of X){
 let count=0;const r=[];
 for(const t of L){
  const x=[a[0],b[0],t[0]],y=[a[1],b[1],t[1]],z=[a[2],c,t[2]];
  if(P.some(p=>{const u=F[x[0]][y[p[0]]],v=F[x[1]][y[p[1]]],w=F[x[2]][y[p[2]]];return P.some(s=>u===z[s[0]]&&v===z[s[1]]&&w===z[s[2]]); })){
   count++;byShared[t.filter((v,k)=>v===a[k]||v===(k===2?c:b[k])).length]++;r.push(t);
  }
 }
 hist[count]=(hist[count]||0)+1;if(!rc.length)rc.push([a,b,c,r]);
}
const pairs=[new Map(),new Map(),new Map()], missing=new Set();
for(const [a,b,c] of X){
 const V=[[a[0],b[0]],[a[1],b[1]],[a[2],c]];
 for(const [i,[x,y]] of V.entries()){
  const yes=i===0?H[x].includes(y):!coc[x-50].some(v=>coc[y-50].includes(v));
  if(!yes)throw Error("nonedge in Hafner chart");
  const k=[Math.min(x,y),Math.max(x,y)].join();
  pairs[i].set(k,(pairs[i].get(k)||0)+1);
 }
 for(const x of V[0])for(const y of V[1])for(const z of V[2])if(F[x][y]!==z){
  const k=[x,y,z].join();if(missing.has(k))throw Error("missing face repeated");missing.add(k);
 }
}
if(X.length!==1750||[...inc.values()].some(n=>n!==4)||hist[0]!==1750||
   pairs.some(M=>M.size!==175||[...M.values()].some(n=>n!==10))||
   missing.size!==7000)throw Error("census");
console.log(X.length, hist, rc[0].slice(0,3));```
