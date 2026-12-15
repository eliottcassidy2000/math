# The first nonorientable saturated cube-chart carrier

[The largest thin square-chart bank](./tournament_cube_sharp_size_surface_gluing_obstruction_20261215.md) uses \(d2^{d-2}\) coordinate squares and every physical edge twice. Its cyclic-coordinate example is orientable. Here saturation first allows an **ordinary nonorientable surface** at \(d=6\), not merely a singular square complex. This is relevant when face signs are lifted from binary parity to an integral phase: the top obstruction can be pure 2-torsion.

## Explicit 96-face witness

In \(Q_6\), index axes \(0,\ldots,5\). For a square on axes \(i<j\), take its base vertex with the \(i,j\)-bits zero. Compress the other bits in increasing coordinate order to an index \(b\) between 0 and 15. Select the square iff bit \(b\) in the following hexadecimal mask is 1. Omitted pairs have mask zero.

    01:5555  03:cccc  04:cccc  05:3333  12:5555  14:aaaa  15:cccc  23:bbbb  24:4444  25:aaaa  34:0f0f  35:4444  45:1111

The carrier uses all 64 vertices and 192 edges, with 96 faces. Vertex links are connected 2-regular graphs, hence 6-cycles. There is one connected face dual. For nonorientability, orient each reference square by first moving along its lower-numbered axis, then its higher-numbered axis. Traversing this closed dual walk requires a net orientation reversal (face triples are base vertex, two axes):

    [[0,0,1],[0,0,5],[1,2,5],[1,2,3],[4,0,3],[0,2,3],[0,1,2]]

There is thus no way to choose consistent surface orientations. The Euler characteristic is \(-32\).

## Minimal dimension and replay

A vertex link in a saturated bank on \(Q_d\) is a simple 2-factor on \(d\) directions: faces give link edges, and each physical edge is used twice. For \(d=3,4,5\) this must be a single cycle. Permuting coordinate axes lets the cycle at vertex zero be fixed as \(0,1,\ldots,d-1,0\). For \(d=3,4,5\) respectively, the exact numbers of completions of that fixed root link are \(1,1,6\), all orientable. The following replay orients all candidates, with no symmetry quotient after fixing the root link. It also checks the six-dimensional manifest.

```js
const masks=Object.fromEntries("01:5555  03:cccc  04:cccc  05:3333  12:5555  14:aaaa  15:cccc  23:bbbb  24:4444  25:aaaa  34:0f0f  35:4444  45:1111".trim().split(/ +/).map(z=>{const [k,v]=z.split(":");return [k,parseInt(v,16)]}));
function cube(d) {
  const faces=[], edges=new Map();
  for(let x=0;x<1<<d;x++) for(let i=0;i<d;i++) for(let j=i+1;j<d;j++) {
    if(x&((1<<i)|(1<<j))) continue;
    const ee=[[x,i,1],[x|1<<i,j,1],[x|1<<j,i,-1],[x,j,-1]];
    const f=faces.length; faces.push([x,i,j,ee]);
    for(const [a,b,s] of ee) {const k=a+"/"+b;if(!edges.has(k))edges.set(k,[]);edges.get(k).push([f,s]);}
  }
  return [faces,edges];
}
function classify(d,F,E,a) {
  const graph=F.map(()=>[]),links=Array.from({length:1<<d},()=>Array.from({length:d},()=>[]));
  for(const v of E.values()) {
    const e=v.filter(([f])=>a[f]===1);
    if(e.length!==2)throw Error("not saturated");
    const [[x,s],[y,t]]=e;graph[x].push([y,-s*t]);graph[y].push([x,-s*t]);
  }
  F.forEach(([x,i,j],f)=>{if(a[f])for(const y of [x,x|1<<i,x|1<<j,x|1<<i|1<<j]){links[y][i].push(j);links[y][j].push(i);}});
  for(const L of links) {
    if(L.some(x=>x.length!==2))throw Error("link degrees");
    const X=new Set([0]);for(const i of X)for(const j of L[i])X.add(j);
    if(X.size!==d)throw Error("singular vertex");
  }
  const start=a.indexOf(1), queue=[start], val=[];val[start]=1;let oriented=true;
  for(let k=0;k<queue.length;k++){const u=queue[k];for(const [v,c] of graph[u]){
    if(!val[v]){val[v]=c*val[u];queue.push(v);}else if(val[v]!==c*val[u])oriented=false;
  }}
  if(queue.length!==a.reduce((x,y)=>x+y,0))throw Error("dual disconnected");
  return oriented;
}
for(let d=3;d<=5;d++){
  const [F,E]=cube(d), adj=F.map(f=>f[3].map(([a,b])=>E.get(a+"/"+b)));
  const a=F.map(([x,i,j])=>x===0?+(j===i+1||i===0&&j===d-1):-1);let count=0;
  function search(a){
    let changed=true;
    while(changed){changed=false;for(const v of E.values()){
      const yes=v.filter(([f])=>a[f]===1).length, unknown=v.filter(([f])=>a[f]<0);
      if(yes>2||yes+unknown.length<2)return;
      if(unknown.length&&(yes===2||yes+unknown.length===2)){
        for(const [f] of unknown)a[f]=yes===2?0:1;changed=true;
      }
    }}
    const f=a.indexOf(-1);if(f<0){if(!classify(d,F,E,a))throw Error("nonorientable");count++;return;}
    const b=a.slice();a[f]=0;b[f]=1;search(a);search(b);
  }
  search(a);if(count!==[1,1,6][d-3])throw Error("census");
}
const [F,E]=cube(6);
const a=F.map(([x,i,j])=>{let b=0,k=0;for(let h=0;h<6;h++)if(h!==i&&h!==j)b|=((x>>h)&1)<<k++;return (masks[""+i+j]>>b)&1;});
if(a.reduce((x,y)=>x+y,0)!==96||classify(6,F,E,a))throw Error("witness");
```

## What changes over a phase ring

Use a signed cellular face boundary with any abelian group \(A\) of phase values. The face-equation matrix has one column per physical edge, with its two entries \(\pm1\) at the incident faces. Choose a spanning tree of the face dual. On reversing individual face reference orientations, the dual tree columns become ordinary differences, and identify all face coordinates in the cokernel. Every remaining column is then either zero or \(\pm2\) times that last coordinate. The net reversal above forces a \(\pm2\) column, so the sole obstruction is a **signed total in \(A/2A\)**, rather than a full total in \(A\), which is what the orientable example gives.

For finite \(A\), after a compatible prescription and vertex switching, the witness has \(|A|^{33}|A[2]|\) possible marked-edge classes; the orientable \(Q_6\) cyclic-coordinate carrier has \(|A|^{34}\). Indeed the nonzero face matrix has \(95\) unit Smith entries and one entry \(2\), and the vertex gauges remove \(63\) free edge coordinates. At \(A=\mathbb F_2\) both carriers have \(2^{34}\) classes and a single parity obstruction. At \(A=\mathbb Z/2^k\mathbb Z\) the witness has \(2^{33k+1}\) classes and only a one-bit obstruction, whereas the orientable carrier has \(2^{34k}\) classes and a full \(k\)-bit obstruction. At odd prime powers the witness has no face obstruction at all. Deleting any one face removes the remaining obstruction because a dual tree can be rooted at the omitted face and all other equations solved along it.

This is a finite square-chart test with an explicitly named integral gluing matrix. It makes no assertion about a Chowla estimate or a released arithmetic comparison.
