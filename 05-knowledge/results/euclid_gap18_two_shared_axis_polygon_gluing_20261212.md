# Two shared tensor axes block heptagon gluings but give nine hexagon fills

This complements the [point and shared-axis hexagon gluing](https://github.com/eliottcassidy2000/math/commit/a3def4fb92c70888985c2ae63264ad187fb39603). Fix the common marked flag 0000 in a four-coordinate ternary tensor grid. Use two three-coordinate charts, with common axes 1 and 2, and with respective private axes 3 and 4. Take a marked chordless hexagon or heptagon in each chart. Require the two circuits to meet only at the common mark, then delete that mark and take the resulting boundary. We count ordered chart choices, not all possible circuits on four coordinates.

| Arm sizes | Ordered choices | Meet only at the mark | Chordless circuit boundaries | Minimum fills, per surviving pair |
|---|---:|---:|---:|---|
| 6 and 6 | 64 | 48 | 16 | Nine fills, each of size 10 |
| 6 and 7 | 224 | 144 | 0 | — |
| 7 and 7 | 784 | 456 | 0 | — |

All 16 hexagon-pair boundaries are distinct at this fixed marked chart pair. All nine of their minimum fills stay in the union of the two charts; allowing triangles in mixed private directions adds no minimum fills. Thus a second shared coordinate does not simply improve the one-axis seam: it can create boundary chords before filling even starts. It also gives more fill choices than the unique one-axis hexagon fill.

For an example the two punctured hexagons are
```
0110 1020 1210 2120 2200
0201 1100 1202 2002 2101
```
and we restore 0000 to each arm before gluing.

## Finite certificate

In the 27-point chart enumerate all marked six- and seven-subsets with XOR zero and pairwise Hamming distance at least two. There are 8 and 28. Embedding each by inserting a zero in its absent coordinate gives the two banks. A cross-arm chord is just a pair at Hamming distance one. The XOR relation after the mark is removed is automatic; check circuit minimality by requiring binary rank one less than the boundary size.

In a fill of size equal to the chordless boundary size there is exactly one boundary flag per triangle. The triangle through a specified boundary flag on a specified coordinate line is unique. Its auxiliary contribution is the two other flags on that line. Count assignments of one line per boundary flag whose auxiliary XOR is empty, by matching the parity masks of the two halves. Each such assignment is a distinct fill because its triangles are identified by their unique boundary flags. Counting again with any triangle outside the chart union disallowed gives the same nine for all 16 circuits. The lower bound of ten requires no assumption about the chart or even the four-coordinate tensor model. Within a larger tensor block, [minimum fill isolation](https://github.com/eliottcassidy2000/math/commit/db0f3301c07c8d06018352e5cb69002c77c2ffb9) keeps the fills inside these four coordinates; the [outside matching argument](https://github.com/eliottcassidy2000/math/commit/89a694bc9cb9b9ca66851aabbe67179b12a1726a) then transfers the counts to the full comparison board at a tensor horizon.

## Exact replay

```js
console.log(JSON.stringify((()=>{

function build(n){
 let B=[{v:1,w:[]}];
 for(let j=0;j<n;j++){const k=1<<j;B=B.flatMap(({v,w})=>[v,v<<k,v^(v<<k)].map((y,i)=>({v:y,w:w.concat(i)})));}
 return B;
}
const ham=(u,v)=>u.reduce((s,a,i)=>s+(a!==v[i]),0);
const core=build(3), blocks={6:[],7:[]};
for(const n of [6,7]){
 const a=[0];
 function rec(i,v){
  if(a.length===n){if(!v)blocks[n].push(a.slice(1));return;}
  for(let j=i;j<=core.length-(n-a.length);j++)if(a.every(x=>ham(core[x].w,core[j].w)>=2)){
    a.push(j);rec(j+1,v^core[j].v);a.pop();
  }
 }
 rec(1,core[0].v);
}
const B=build(4), idx=new Map(B.map(({w},i)=>[w.join(),i]));
const lift=(arm,W)=>arm.map(i=>{const w=core[i].w;return idx.get(W===0?w.concat(0).join():[w[0],w[1],0,w[2]].join());});
const left={6:blocks[6].map(x=>lift(x,0)),7:blocks[7].map(x=>lift(x,0))};
const right={6:blocks[6].map(x=>lift(x,1)),7:blocks[7].map(x=>lift(x,1))};
const legal=B.map(({w},x)=>B.map(({w:v})=>ham(w,v)>=2));
const pairs=B.map(({w})=>w.map((a,i)=>{
 let m=0n;
 for(const b of [0,1,2])if(b!==a){const u=w.slice();u[i]=b;m^=1n<<BigInt(idx.get(u.join()));}
 return m;
}));
function rank(a){let k=0, P=new Uint16Array(16);
 for(const id of a){let x=B[id].v;for(let j=15;j>=0;j--)if(x&(1<<j)){if(P[j])x^=P[j];else{P[j]=x;k++;break}}}
 return k;
}
const cached=new Map();
function count(s,local=false){
 const key=[local,s.join()].join();if(cached.has(key))return cached.get(key);
 const t=s.length>>1, H=new Map();
 const opts=s.map(x=>pairs[x].filter((_,i)=>!local||!((B[x].w[2]&&i===3)||(B[x].w[3]&&i===2))));
 function dfs(j,m){
  if(j===t){H.set(m,(H.get(m)||0)+1);return;}
  for(const z of opts[j])dfs(j+1,m^z);
 }
 let n=0;dfs(0,0n);
 function find(j,m){
  if(j===s.length){n+=H.get(m)||0;return;}
  for(const z of opts[j])find(j+1,m^z);
 }
 find(t,0n);cached.set(key,n);return n;
}
const out={};
for(const [u,v] of [[6,6],[6,7],[7,7]]){
 const s={pair:0,onlyMark:0,noChord:0,circuits:0,local:{},fills:{},witness:{},unique:{}};
 const Seen=new Set();
 for(const a of left[u]) for(const b of right[v]){
  s.pair++;
  if(a.some(x=>b.includes(x)))continue;s.onlyMark++;
  if(a.some(x=>b.some(y=>!legal[x][y])))continue;s.noChord++;
  const g=a.concat(b).sort((a,b)=>a-b);
  if(rank(g)!==g.length-1)continue;s.circuits++;
  const F=count(g), f=count(g,true), k=g.join();s.local[f]=(s.local[f]||0)+1;s.fills[F]=(s.fills[F]||0)+1;
  if(!s.witness[F])s.witness[F]=[a,b].map(X=>X.map(i=>B[i].w.join("")));
  if(!Seen.has(k))s.unique[F]=(s.unique[F]||0)+1;Seen.add(k);
 }
 out[[u,v]]=s;
}
return {block:Object.fromEntries(Object.entries(blocks).map(([k,v])=>[k,v.length])),out};

})(),null,2));
```
