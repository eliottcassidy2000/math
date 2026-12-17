# Forty-two is the first two-axis error rung in the 24-tile area ladder

Fix the published integer Mondrian layout's outside rectangle and **named contacts**, require the published width and half-height parities, and impose normalized area congruence modulo 2^e. Let D=2^(e−8), for 10≤e≤16. Measure maximum full tile-area error in its residue quantum 2^(e+1).

The earlier [full area ladder and equality census](https://github.com/eliottcassidy2000/math/blob/800995eb39ab354ff7630f1495cab1e9af1692b3/research/mondrian-24-area-congruence-all-extremizing-layouts.md) identifies the first nonzero rung 11 and its two width-only moves. The new threshold is **42**: this is the first rung where any coordinate besides vertical cut 12663 can move. At rung 41 there are exactly **seven** layouts (including the reference), and at rung 42 there are exactly **twenty-one**. In both cases the entire survivor set is explicit:

    rung ≤41 (tested at 41): (Δx_12663,Δy_11550)=(jD,0),     −3≤j≤3;
    rung 42:                 (Δx_12663,Δy_11550)=(jD,4kD),   −3≤j≤3, −1≤k≤1.

All other coordinates equal their published values. Each of the 21 layouts at the threshold preserves every named adjacency and tiles the same box. At e=16, the seven k=+1 layouts move the horizontal coordinate past an unrelated seam coordinate, so a test that insisted on the global sorted order of both axes would incorrectly discard them. Their actual contacts survive, checked by positive-length shared sides and the absence of interior overlap.

## Why 42, and what the extra axis costs to read

The width seam changes only tiles {11,12,14,18}; the largest opposing height is 5632=11·512. The new horizontal seam changes only {1,15,23}; the largest opposing width is 5376=21·256, so a step of 4D costs 42·2^(e+1) raw area units. These sets are disjoint. The two perturbation parameters therefore coexist as a literal product, with error at (j,k) exactly max(11|j|,42|k|) in residue quanta. The 42 here is a weighted contact-cut threshold, not a lower bound on the number of rectangles in a square tiling and not a reason for the 42-piece square construction.

For exact reports of a queried tile's two sides, one read on either named support determines the corresponding coordinate displacement, and all other reads are constant. At rung 42, the sharp fixed budgets are **2 / 4 / 6** for clean, one flagged erasure, and one wrong report. These follow by identifying each coordinate with its own disjoint reporting sites. The sharp adaptive budgets are **2 / 3 / 5**: one flagged erasure can be replaced by an unused reporting label; with one error, read both coordinates twice, then audit the one that disagrees. The original all-clean path must read each coordinate twice to rule out a hidden lie. A four-read strategy would therefore read both exactly twice; changing the last reply yields the same transcript for a pure one-axis variation and the original, each with one wrong report. For the exact rung-41 model only the width support exists, and the three budgets are 1 / 2 / 3 in either mode. These are sharp even for simply certifying the reference. This is a concrete higher-precision example of the [two-cut read spectrum](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md), beyond that paper's disjointness-by-small-cap proof.

## The two top bits

The same test at e=17 leaves 7 layouts at rung 41 and 14 at rung 42. The width steps still range from −3 to 3; the horizontal move can now only go down or stay put, since going up leaves the box. The two disjoint supports and both read-budget formulas are unchanged there. At e=18 this particular transition closes: both caps admit only the original and the two width-only steps ±D. This last statement does not classify higher caps at e=18.

## Exact replay and lower certificate

Use the published equality-census endpoint filter: factor all area values in range, keep paired side differences satisfying parity, use the cut–flow bound to discard impossible negative products, impose fixed-boundary interval bounds, and branch only after no more unsupported coordinate values can be dropped. A safe gcd/lcm pass also propagates the exact divisibility of contact differences before opening large coordinate domains: an edge with all increments divisible by g transmits gcd(g,k) from a vertex known to be a multiple of k, and incoming constraints combine by lcm. Test caps 41 and 42, not each intermediate cap: all lower candidates are subfamilies of the cap-41 list by monotonicity. The solver intentionally ignores geometric contact order until the final check. Hence its exhaustive lists also exclude hidden mixed-axis moves in the larger positive-incidence relaxation. The final pairwise overlap/adjacency check certifies every survivor as an actual layout of the exact named diagram.

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

function exact(e,E){
const p=2**e,A=4435200,W=V.map(([a,b])=>b-a),Hh=H.map(([a,b])=>(b-a)/2),vert=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const t=Array.from({length:24},()=>[]);
for(let k=-Math.floor(E/(2*p));k<=Math.floor(E/(2*p));k++){const N=A+k*p;
 for(let j=1;j*j<=N;j++)if(N%j===0)for(const x of j*j===N?[j]:[j,N/j]){const y=N/x;if(x>16128||y>6600)continue;
 for(let i=0;i<24;i++)if(!((x^W[i])&1)&&!((y^Hh[i])&1))t[i].push([(x-W[i])/2,(y-Hh[i])/2]);
}}
const cap=t.reduce((s,a)=>s+Math.max(...a.map(([x,y])=>x*y)),0);
for(let i=0;i<24;i++)t[i]=t[i].filter(([x,y])=>x*y>=-cap);
const X=vert(V),Y=vert(H),nv=X.length+Y.length;
const edge=V.map(([a,b],i)=>[X.indexOf(a),X.indexOf(b),Y.indexOf(H[i][0])+X.length,Y.indexOf(H[i][1])+X.length]);
const fixed=[0,X.length-1,X.length,nv-1];
const U=Array(nv).fill(Infinity);fixed.forEach(i=>U[i]=0);
for(let q=0;q<nv;q++)for(let i=0;i<24;i++)for(let d=0;d<=1;d++){const [a,b]=edge[i].slice(2*d,2*d+2),c=Math.max(...t[i].map(z=>Math.abs(z[d])));U[a]=Math.min(U[a],U[b]+c);U[b]=Math.min(U[b],U[a]+c);}

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), lcm=(a,b)=>a&&b?a/gcd(a,b)*b:0;
const M=Array(nv).fill(1); fixed.forEach(i=>M[i]=0);
const G=t.map(a=>[0,1].map(d=>a.reduce((z,p)=>gcd(z,p[d]),0)));
let ch=true;while(ch){ch=false;for(let i=0;i<24;i++)for(let d=0;d<2;d++){
 const [a,b]=edge[i].slice(2*d,2*d+2);
 for(const [u,v] of [[a,b],[b,a]]){const q=lcm(M[u],gcd(M[v],G[i][d]));if(q!==M[u]){M[u]=q;ch=true;}}
}}
function domains(){
return U.map((u,i)=>{
 if(!M[i])return new Set([0]);
 const axis=i<X.length?0:1,o=axis?Y[i-X.length]:X[i],step=axis?4:2,hi=axis?13200:16128;
 const a=Math.ceil(Math.max(-u,-o/step)/M[i]),b=Math.floor(Math.min(u,(hi-o)/step)/M[i]);
 return new Set(Array.from({length:b-a+1},(_,k)=>(a+k)*M[i]));
});
}
let calls=0;const hits=[];
function f(D,active){
 calls++;
 let changed=true;
 while(changed){changed=false;
 for(let i=0;i<24;i++){
  const [a,b,c,d]=edge[i],R=[new Set(),new Set(),new Set(),new Set()],L=[];
  for(const [x,y] of active[i]){const P=[],Q=[];
    for(const h of D[a])if(D[b].has(h+x))P.push(h);
    if(!P.length)continue;
    for(const h of D[c])if(D[d].has(h+y))Q.push(h);
    if(!Q.length)continue;
    L.push([x,y]);for(const z of P){R[0].add(z);R[1].add(z+x);}for(const z of Q){R[2].add(z);R[3].add(z+y);}
  }
  if(!L.length)return null;
  for(let j=0;j<4;j++)if(R[j].size<D[edge[i][j]].size){changed=true;D[edge[i][j]]=R[j];}
  active[i]=L;
 }}
 let x=-1;for(let i=0;i<nv;i++)if(D[i].size>1&&(x<0||D[i].size<D[x].size))x=i;
 if(x<0){const out=D.map(d=>d.values().next().value);hits.push(out);return null;}
 for(const z of D[x]){const Q=D.slice();Q[x]=new Set([z]);const v=f(Q,active.slice());if(v)return v;}
 return null;
}
const v=f(domains(),t);
return {e,E,calls,hits,x:X,y:Y};
}

const step=e=>2**(e+1);
function contacts(X,Y){
 let k=[],area=0;
 for(let i=0;i<24;i++){
  const [a,b]=X[i],[c,d]=Y[i];if(a>=b||c>=d)return null;
  area+=(b-a)*(d-c);
  for(let j=0;j<i;j++){
   const [A,B]=X[j],[C,D]=Y[j];
   const w=Math.min(b,B)-Math.max(a,A),h=Math.min(d,D)-Math.max(c,C);
   if(w>0&&h>0)return null;
   if(w===0&&h>0)k.push([i,j,"x"]);
   if(h===0&&w>0)k.push([i,j,"y"]);
  }
 }
 return area===16128*13200?k.flat().join(","):null;
}
const ref=contacts(V,H);
for(let e=10;e<=18;e++)for(let t of [41,42]){
 const q=exact(e,t*step(e)),dx=2**(e-8);
 const got=[];
 for(const u of q.hits){
  const arr=u.map((z,i)=>z*(i<q.x.length?2:4));
  const X=V.map(a=>a.map(x=>x+arr[q.x.indexOf(x)]));
  const Y=H.map(a=>a.map(y=>y+arr[q.x.length+q.y.indexOf(y)]));
  if(contacts(X,Y)!==ref)throw Error("wrong contacts");
  const ax=arr[q.x.indexOf(12663)],ay=arr[q.x.length+q.y.indexOf(11550)];
  if(arr.some((z,i)=>z!==0&&i!==q.x.indexOf(12663)&&i!==q.x.length+q.y.indexOf(11550)))throw Error("extra seam");
  const err=X.map(([a,b],i)=>(b-a)*(Y[i][1]-Y[i][0])-8870400);
  if(err.some(v=>v%step(e)||Math.abs(v)>t*step(e)))throw Error("area");
  got.push([ax/dx,ay/(4*dx)].join(":"));
 }
 const want=[];for(let x=(e===18?-1:-3);x<=(e===18?1:3);x++)for(let y of t===41||e===18?[0]:e===17?[-1,0]:[-1,0,1])want.push([x,y].join(":"));
 if(got.sort().join()!==want.sort().join())throw Error("not exact");
}
```
