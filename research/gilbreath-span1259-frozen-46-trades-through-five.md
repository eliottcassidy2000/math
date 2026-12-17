# The sharp span-1259 46-cycle has a connected three-edge trade

Freeze the vertices and the 46 distinct guard lengths of the [sharp full-wheel 46-cycle](https://github.com/eliottcassidy2000/math/blob/ee28a117c82c1130b51a8d6547c6f516d71c40ac/research/gilbreath-full-wheel-sharp-46-cycle-span.md). Apply the [fixed-site trade test](https://github.com/eliottcassidy2000/math/blob/b7d788c5895f6eb51332cc6cf99f9fe20de6c678/research/gilbreath-fixed-site-four-and-five-edge-trades-42.md), preserving degree two and the entire length palette. The exact counts are:

| Changed edges | All trades | Connected trades |
|---:|---:|---:|
| 2 | 0 | 0 |
| 3 | 1 | 1 |
| 4 | 2 | 1 |
| 5 | 1 | 1 |

Unlike the two pinned span-1103 forty-two cycles, the 46 witness can already change at three edges without disconnecting. Its unique connected three-edge trade removes
```
(276,1139), (126,1067), (204,1217)
```
and inserts
```
(276,1217), (126,1139), (204,1067).
```
The lengths 863,941,1013 rotate once. The connected four-edge trade removes (162,1019),(210,1007),(222,1109),(150,1097) and inserts (162,1109),(210,1097),(222,1019),(150,1007). Its paired rectangles use left pairs {162,222}, {210,150} and right pairs {1019,1109}, {1007,1097}; both have center 872 and unordered spacings {60,90}. They exchange opposite pairs of lengths. Thus the paired-rectangle mechanism **can** preserve a single connected cycle on a pinned board.

The unique five-edge move is also connected; its removed edges share right vertex 1211 twice. This matters for the enumeration: do not require the deleted edges to be a matching.

## Complete replay

The deletion preserves the two lists of endpoints with multiplicities. Enumerate which right incidences get paired with the retained ordered list of left incidences, keeping every moved prime length once and requiring all inserted edges to be previously absent. Distinct assignments of repeated endpoint copies are deduplicated by their actual edge sets. Then compute connected components on the full fixed vertex set.

```js
const w=[0,1259,42,1025,6,1187,84,1181,480,1121,474,1151,180,899,90,1019,162,1139,276,935,54,1007,210,1049,222,1109,60,1247,24,1175,12,1205,384,1067,126,869,216,977,204,1217,186,1097,150,1211,120,1229];
function run(w,k){
 const E=w.map((x,i)=>x<w[(i+1)%w.length]?[x,w[(i+1)%w.length]]:[w[(i+1)%w.length],x]), U=new Set(E.map(e=>e.join(","))), n=w.length;
 const I=[],out=[];
 function test(){
   const R=I.map(i=>E[i]), A=R.map(e=>e[0]), B=R.map(e=>e[1]), P=R.map(([a,b])=>b-a);
   const opts=A.map(a=>B.map((b,j)=>[j,b-a]).filter(([j,d])=>P.includes(d)&&!U.has(a+","+B[j])));
   const sets=new Set(), J=[],S=[];
   function pm(i,sel){
    if(i===k){
      const K=S.map(e=>e.join(",")).sort().join(";");if(sets.has(K))return;sets.add(K);
      const adj=new Map(w.map(x=>[x,[]]));for(const [a,b] of E.filter((e,t)=>!I.includes(t)).concat(S)){adj.get(a).push(b);adj.get(b).push(a);}
      let comps=0;const seen=new Set();for(const x of w)if(!seen.has(x)){comps++;const Q=[x];seen.add(x);for(let t=0;t<Q.length;t++)for(const z of adj.get(Q[t]))if(!seen.has(z)){seen.add(z);Q.push(z);}}
      out.push({R,S:S.slice(),J:J.slice(),comps});
      return;
    }
    for(const [j,d] of opts[i])if(!(sel>>j&1)&&!S.some(([a,b])=>b-a===d)){S.push([A[i],B[j]]);J.push(j);pm(i+1,sel|1<<j);J.pop();S.pop();}
   }pm(0,0);
 }
 function choose(a){if(I.length===k){test();return;}for(let i=a;i<=n-k+I.length;i++){I.push(i);choose(i+1);I.pop();}}
 choose(0);return out;
}
const want=[[0,0],[1,1],[2,1],[1,1]];for(let k=2;k<=5;k++){const t=run(w,k);if(String([t.length,t.filter(q=>q.comps===1).length])!==String(want[k-2]))throw Error("census "+k);}

```

The [rooted versus unrooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests distinguishing edge assignments, actual edge sets, and connected realizations. The guards remain modular; this does not assert any consecutive-prime occurrence.
