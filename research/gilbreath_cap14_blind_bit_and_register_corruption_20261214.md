# Move the trusted window to survive an unflagged wrong read

In the cap-14, mode-2 wheel-admissible relative-shape bank of 58 labels, use the zero-based depth-45 Rule 90 row, offset 1, length 10, as trusted data. A *single fixed retained checksum bit*, computed after the raw taps are corrupted and without knowing the error or its location, recovers the shape. Exactly **6 distinct bit taps** are needed for one wrong bit, and exactly **7 distinct bit taps** for one wrong half-gap register. A register error may arbitrarily change all tapped bits in that gap. Tap ID is three times the gap address plus its bit index. Witnesses are respectively `30,32,36,136,138,140` and `32,35,36,126,132,135,140`.

This is the latest possible depth, and ten is the shortest width at that depth for either unflagged error model. All 171 raw bits on this particular width-ten chart give exactly radii five bit errors and one register error, with one retained bit. No assumption that these shapes occur on consecutive primes is needed. This does not bound the true prime-2 wall.

## Signed-component test

Use the paired words only in doubleton trusted fibers. More than two different shapes in one trusted fiber cannot be labelled with a single retained bit even without faults. For each paired endpoint let its metric ball consist of all possible received words at radius r. The checksum must be constant on that ball and opposite on the ball of the other endpoint in its fiber: fix one possible observation for the other endpoint and compare with every possible observation for the first endpoint. Equality constraints therefore join endpoints at distance at most 2r (exact condition for their binary, or grouped-coordinate, balls to intersect); each native collision pair has an inequality constraint. A signed graph traversal assigns the bit iff consistent. Extend it arbitrarily to unused observations. Unlike ordinary erased-bit tests, the equality edges can link errors of different types and locations, and a bound on paired distances alone is not sufficient.

At this depth and width there are seven collision pairs. The first two have difference support in disjoint four-register sets, respectively 43–46 and 9–12, with 12 differing bits apiece. At least three differences in each support must be sampled to survive one bit error, so six taps is sharp. For register errors, six taps would have to spread three on distinct registers of each support. This leaves exactly 11,664 candidates, all inconsistent in the signed graph; the seven-tap transcript passes. At depth 45 each narrower block either has a larger fiber or fails the signed test even with all bits. The full depth-46 row has a fiber of size at least three, and every deeper window is a deterministic function of that full row.

The [flagged depth-44 repair](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) has a different trusted width and cannot handle an unflagged wrong bit even with all taps: a pair differs in just two bits. The [predecessor transport result](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) explains why recovering the whole capped suffix can be worth paying for: it retains the edge needed to evaluate a supplied predecessor, where decision-only readouts need not transport.

Archive transfers: [permanent Fermat slots](https://github.com/eliottcassidy2000/abstract-structures/commit/4746a7014c72d1484ad1ae67e2b94e333f3fefdc) prompted distinguishing an unavailable coordinate from a wrong reply; [Golay centroid cells](https://github.com/eliottcassidy2000/abstract-structures/commit/e24953fe46a07e6022cebed40ead3b958d3942f4) suggested keeping a separate cell label and using radius balls only within the information still owed; [carry-adjusted Pfaffian rank](https://github.com/eliottcassidy2000/abstract-structures/commit/02a4f0b756f5923d77fd42cb528c826a9a2e8e32) suggested contracting the equality relations before reading parity around cycles. This last transfer uses only the principle of retaining an effective relation, not a Pfaffian formula for the code.

## Exact replay (Node.js)

Reuse [the pinned shape generator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), before the first `const S=shapes()`, and append:

```js

function test(X,T,r,kind='bit'){
 const N=X.length, rad=2*r, adj=Array.from({length:N},()=>[]);
 for(let a=0;a<N;a++){adj[a].push([a^1,1]);for(let b=a+1;b<N;b++){
  const ds=new Set;let ct=0;
  for(const p of T)if(X[a][p]!==X[b][p]){if(kind==='bit')ct++;else{ds.add(p/3|0);ct=ds.size;}if(ct>rad)break;}
  if(ct<=rad){adj[a].push([b,0]);adj[b].push([a,0]);}}}
 const c=[];for(let a=0;a<N;a++)if(c[a]===undefined){c[a]=0;const q=[a];for(const u of q)for(const [v,w] of adj[u]){const z=c[u]^w;if(c[v]===undefined){c[v]=z;q.push(v);}else if(c[v]!==z)return null;}}return c;
}
const S=shapes(), A=(b)=>{if(!b)throw Error("certificate failed");};
const n=58,X=S[n].map(w=>w.slice(1).flatMap((v,i)=>{const a=(v-w[i])/2;return [a&1,a>>1&1,a>>2&1];}));
let rows=X.map(r=>r.filter((_,i)=>i%3===0));
function fold(){rows=rows.map(r=>r.slice(1).map((v,i)=>v^r[i]));}
function f(k,j){const m=new Map;rows.forEach((r,i)=>{const key=r.slice(j,j+k).join('');if(!m.has(key))m.set(key,[]);m.get(key).push(i);});return [...m.values()];}
for(let d=0;d<45;d++)fold();
for(let k=1;k<=9;k++)for(let j=0;j+k<=rows[0].length;j++){
 const F=f(k,j);if(F.some(e=>e.length>2))continue;
 const Y=F.filter(e=>e.length===2).flat().map(i=>X[i]);const T=X[0].map((_,i)=>i);
 A(!test(Y,T,1,'bit'));A(!test(Y,T,1,'gap'));
}
const F=f(10,1);A(F.every(e=>e.length<=2));const Y=F.filter(e=>e.length===2).flat().map(i=>X[i]);A(Y.length===14);
const C=Y.filter((_,i)=>i%2===0).map((a,i)=>a.flatMap((v,p)=>v===Y[2*i+1][p]?[]:[p]));
A(C[0].length===12&&C[1].length===12);
const G=c=>[...new Set(c.map(p=>p/3|0))];
A(G(C[0]).every(g=>!G(C[1]).includes(g)));
A(test(Y,[30,32,36,136,138,140],1,'bit'));
A(test(Y,[32,35,36,126,132,135,140],1,'gap'));
const triples=L=>L.flatMap((a,i)=>L.slice(i+1).flatMap((b,j)=>L.slice(i+j+2).flatMap(c=>G([a,b,c]).length===3?[[a,b,c]]:[])));
let count=0;
for(const a of triples(C[0]))for(const b of triples(C[1])){A(!test(Y,[...a,...b],1,'gap'));count++;}
A(count===11664);
const T=X[0].map((_,i)=>i);
A(test(Y,T,5,'bit')&&!test(Y,T,6,'bit'));
A(test(Y,T,1,'gap')&&!test(Y,T,2,'gap'));
fold();A(f(rows[0].length,0).some(e=>e.length>=3));
console.log("58 labels: deepest 45; width 10; exact 6/7 taps; full noise limits 5/1");

```
