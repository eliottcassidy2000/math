# The 24-tile geometric area-congruence ladder stops at bit 19

Fix the published positive integer contact diagram and outside box. Require every width and half-height to keep its published parity. In addition require each **normalized** area (width times half-height) to keep its value modulo 2^e. This varies *the area condition*, not the modulus on the two sides. It extends the [sharp mod-four geometric threshold](https://github.com/eliottcassidy2000/math/blob/af9ab66cdd744c8e2d6dfbb3abb21c5c34832e23/research/mondrian-24-same-parity-area-threshold-and-realizable-mod-four-mask.md), and is distinct from the [authentic-coordinate congruence cutoff](https://github.com/eliottcassidy2000/math/blob/b840db3753809c67e214c7b4463ef12dda8244eb/research/mondrian-24-area-threshold-all-mark-moduli-and-contact-flip.md).

| e | Least maximum raw tile-area error | One attaining move (vertical coordinates) |
|---:|---:|---|
| 0–1 | 7,920 | add 2 to 5376 and 7168 |
| 2–3 | 9,216 | add 2 to 9408, 11088 and 12663 |
| 4–6 | 9,600 | add 2 to 6888 |
| 7–9 | 11,264 | add 2 to 12663 |
| 10–18 | 11·2^(e+1) | add 2^(e−8) to 12663 |
| ≥19 | no distinct layout at any error | — |

For example e=14 costs 360,448 raw units, and e=18 costs 5,767,168. All upper witnesses preserve the full coordinate order on both axes and hence all contacts, by monotone reparameterization of the original diagram. The e=19 pinning assertion is already true in the relaxation with positive lengths and fixed terminal coordinates, without checking contact order. Higher congruences only restrict further.

## Exact finite lower certificate

The lower bound uses the positive contact equations directly, without assuming that a tile can change only one side. For a cap E, enumerate each tile's possible side pair independently: factor the positive integers 4,435,200 + k·2^e with |k|·2^(e+1)≤E, discard widths above 16,128 and half-heights above 6,600, and enforce published parities. In units of two on both normalized axes this gives a finite list of difference pairs (x_i,y_i) per tile.

- **Cut–flow bound.** Their products sum to zero by cut–flow orthogonality, with unimportant common scaling. The sum of the largest positive product available separately in each tile bounds the total positive side of that zero sum. No individual negative product can have larger magnitude. Dropping such pairs is therefore safe.
- **Boundary bounds.** On each contact edge the absolute potential difference is bounded by the largest remaining difference on that edge. Starting from both fixed terminals, iterating weighted triangle inequalities gives finite intervals containing every feasible potential; the replay uses exactly one pass per vertex.
- **Joint endpoint filtering.** For one tile, a pair of side changes survives only when the width difference occurs within the two current width endpoint sets and the height difference occurs within the two height endpoint sets. Retain only endpoint values supported by some such pair. Iterate this deletion without ever assuming the two axes' marginals can be joined arbitrarily. At every lower cap in the table (the claimed threshold minus one raw residue step), this process alone pins all coordinates to the published values, without branching. At e=19 use the entire geometric cap 16,128·13,200−8,870,400, which upper bounds any raw deviation of a tile in the box; the same filtering pins all coordinates.

The divisibility step sizing removes all intermediate caps: any raw area error is a multiple of 2^(e+1). Thus factoring at only the predecessor cap suffices for each lower bound. This also avoids over-interpreting a balanced dot-product relaxation as a solution: at e=13 it allows simultaneous changes, but the endpoint test still pins the diagram below threshold.

Three different archive moves feed the proof: [finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/8b718b947c8e1621bec0de0dd96534289eea1c44/research/mondrian-finite-entropy-pythagoras.md) preserves the independent axis energies, [nearby geometric rival spectra](https://github.com/eliottcassidy2000/math/blob/ede6a0d82c0d6831cf474df8e6e355b59254f1d1/research/mondrian-24-geometric-nearby-rival-spectra-and-tile-banks.md) use weighted boundary paths, and [two coprime projections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-coprime-projections-for-signed-clearing-ideals.md) remind us to retain each individual coupled pair until support is checked. This exact ladder is for the fixed published diagram and box, not an arbitrary tiling.

## Replay
The fallback search is included for clarity about what a singleton leaf means. The lower certificates specifically assert that the root filtering alone suffices. Terminal positions and width/horizontal full heights are copied from the published contact witness.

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
let calls=0;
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
 if(x<0){const out=D.map(d=>d.values().next().value);return out.some(Boolean)?out:null;}
 for(const z of D[x]){const Q=D.slice();Q[x]=new Set([z]);const v=f(Q,active.slice());if(v)return v;}
 return null;
}
const v=f(U.map(e=>new Set(Array.from({length:2*e+1},(_,j)=>j-e))),t);
return {e,E,calls,v,x:X,y:Y};
}
function witness(e,E, G, move){
 const x=[...new Set(V.flat())].sort((a,b)=>a-b),S=new Set(G);
 if(x.some((v,i)=>i&&v+move*(S.has(v)?1:0)<=x[i-1]+move*(S.has(x[i-1])?1:0)))throw "order";
 const dev=V.map(([a,b],i)=>move*(+S.has(b)- +S.has(a))*(H[i][1]-H[i][0]));
 if(Math.max(...dev.map(Math.abs))!==E||dev.some(x=>x%2**(e+1)))throw "upper witness";
}
for(let e=0;e<=18;e++){
 const E=e<=1?7920:e<=3?9216:e<=6?9600:11*2**(Math.max(e,9)+1);
 const q=exact(e,E-2**(e+1));
 if(q.v!==null||q.calls!==1)throw "lower certificate";
 witness(e,E,e<=1?[5376,7168]:e<=3?[9408,11088,12663]:e<=6?[6888]:[12663],2**Math.max(1,e-8));
}
const last=exact(19,16128*13200-8870400);
if(last.v!==null||last.calls!==1)throw "terminal certificate";
```
