# A Pasch trade on nine actual tournament cycles

[Ramanujan's seven-chart example](https://github.com/eliottcassidy2000/math/blob/493124e0d811fb1f3f6689883c3fd55ea8849029/research/ramanujan-pasch-trade-same-tournament-shadow-different-integral-gluing.md) has identical pair counts but cannot take all its faces as directed triangles. The following construction imposes actual cyclic-triple realization without giving up equal named pair counts. It is sharp in the three-shore geometry.

Take three shores A,B,C, each indexed by 0,1,2, orient all cross-arcs A→B→C→A, and use any fixed transitive orientation inside each shore. A label abc means the directed triangle (A_a,B_b,C_c). Keep the following 15 in both banks:
```
002 012 020 021 022 102 112 120 121 200 201 210 212 221 222
```
In the first add 000,011,101,110. In the second add 001,010,100,111. For each fixed pair of indices in two shores on the binary subcube, there is exactly one third index of each parity. Thus the trade preserves every named pair count (and every one-point count) and the entire vertex–face Gram matrix. The cross-shore 1-skeleton is the same complete tripartite graph in both; the nine within-shore pair counts remain zero.

Contract the same spanning tree of the cross-shore graph. There are 27 edges and 9 vertices, hence 19 free integral chord coordinates and 19 faces in each bank. Their signed boundary matrices in this same coordinate system have determinants 2 and −1 in the replay. The first has torsion Z/2; the second has trivial H₁. If the complete tournament's additional nine within-shore edges are included as one-cells, both quotients gain nine free factors and the torsion distinction survives. Do not also implicitly fill unselected triangles.

**Why three shores of size three are necessary for this kind of torsion.** In any three-shore marked-triangle complex with one shore of size two, first add all missing cross edges as one-cells; this does not change torsion. The resulting complex is a union of two cones over graphs on the other two shores, with any uncovered base edges added afterward. The two cones intersect in their common base graph (including all base vertices). Mayer–Vietoris makes H₁ of the union the reduced H₀ of that graph, which is free, and additional edges only add free directions. A shore of size one is the simpler single-cone case. Thus any three-shore cyclic-marked realization with torsion needs at least nine vertices, attained here. No minimality claim for arbitrary nontripartite tournaments is intended.

For the [integral overlap comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75e82a3867e10df61462f0caac7b2cd2a294291d/research/gauss-absolute-shtuka-marked-tournament-hypergraph-torsion-test.md), the example means that even exact observed pair moments and actual cyclic realizability do not specify which mod-two relation lifts; the full named triangle-to-edge differential is indispensable in this test. It is still a finite model, not an arithmetic shtuka construction.

## Exact replay

```js
const n=9,E=[],Par=Array.from({length:n},(_,i)=>i),find=i=>{while(Par[i]!==i)i=Par[i];return i;};
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if((a/3|0)!==(b/3|0))E.push([a,b]);
const ei=new Map(E.map((e,i)=>[e.join(),i])), rem=new Map;
for(const [i,[a,b]] of E.entries())if(find(a)===find(b))rem.set(i,rem.size);else Par[find(a)]=find(b);
const parse=s=>s.split(" ").map(t=>[+t[0],3+ +t[1],6+ +t[2]]);
const P=parse("002 012 020 021 022 102 112 120 121 200 201 210 212 221 222");
const T=[P.concat(parse("000 011 101 110")),P.concat(parse("001 010 100 111"))];
const boundary=(faces,partial)=>faces.map(([a,b,c])=>{
 const Y=Array(partial?rem.size:E.length).fill(0n);for(const [x,y,s] of [[a,b,1],[b,c,1],[a,c,-1]]){
  let k=ei.get([x,y].join());if(partial)k=rem.get(k);if(k!==undefined)Y[k]=BigInt(s);
 }return Y;
});
function det(A){
 A=A.map(x=>x.slice());let d=1n,sg=1n;
 for(let i=0;i<A.length-1;i++){
  let k=i;while(k<A.length&&!A[k][i])k++;if(k===A.length)return 0n;
  if(k!==i){[A[k],A[i]]=[A[i],A[k]];sg=-sg;}
  for(let x=i+1;x<A.length;x++)for(let y=i+1;y<A.length;y++){
   const a=A[x][y]*A[i][i]-A[x][i]*A[i][y];if(a%d)throw Error("division");A[x][y]=a/d;
  }d=A[i][i];
 }return sg*A.at(-1).at(-1);
}
const counts=F=>E.map(e=>F.filter(f=>e.every(a=>f.includes(a))).length);
if(counts(T[0]).join()!==counts(T[1]).join()||counts(T[0]).includes(0))throw Error("pair counts");
if(T.map(t=>det(boundary(t,true))).join()!=="2,-1")throw Error("determinants");
```
