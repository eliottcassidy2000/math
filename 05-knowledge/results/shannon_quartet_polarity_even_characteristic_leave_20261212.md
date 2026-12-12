
# Characteristic two forces an extra polarity-packing leave

In the [polarity guard construction](https://github.com/eliottcassidy2000/math/commit/2be280d763a67ffe6570aaedb49437ec5f461f16), a guard is an anchor C5 and its five diagonals are a packable block of comparisons. The packing uses each comparison at most once. For even q, every such packing leaves at least

    q² + q/2 + 2

comparisons uncovered, rounded upward to the residue class of the full comparison count modulo five. This is larger than the q(q+1)/2 absolute-point incidence bound, by q²/2+2 before rounding. At q=2 it is sharp: the maximum is one guard and the leave is seven. At q=4 equality is already impossible; there are at most 27 guards and at least 25 comparisons in the leave. Separately, in odd characteristic q=3 the exact maximum is six guards and the leave is 24.

## The center–endpoint conservation law

Let r_v be the number of nonanchor comparisons incident to a point v, and s_v the number of comparison pairs with v as their unique common anchor neighbor. For the leave, let ℓ_v and c_v denote the corresponding two counts. A packed guard that passes through v spends two incident comparisons and one centered comparison. Therefore at every point

    ℓ_v − 2 c_v = r_v − 2 s_v.

Over a field of characteristic two, the absolute points of the standard dot product form one line A, given by x+y+z=0. Its pole h=[1,1,1] is nonabsolute and adjacent to all points of that line and no others. Any two different absolute points are nonadjacent: the restriction of the form to their plane is alternating and nondegenerate. Their common anchor neighbor is always h.

An absolute point v has q anchor neighbors and no anchor triangle through it: for any adjacent pair u,v, the common orthogonal projective point is v itself, since v is absolute. Thus r_v=q², s_v=C(q,2), and r_v−2s_v=q. At h, r_h=q²−1 and s_h=C(q+1,2), so the same difference is −(q+1).

Write c for the number of left comparisons between absolute points, b for the number with one absolute endpoint, and l for the number incident to h. The pole is anchored to every absolute point, so these are disjoint types. Its rule gives

    l = 2c − (q+1) ≥ 1.

The lower bound follows since l has odd parity and is nonnegative. In particular c≥q/2+1. Each of the l comparisons incident to h has a center on the absolute line. Summing the conservation law there yields

    2c+b ≥ q(q+1)+2l.

The total leave is therefore at least c+b+l ≥ (q+1)(q−3)+5c ≥ q²+q/2+2. The distinction is that in odd characteristic the comparisons between absolute points distribute their centers across exterior points; here all such comparisons use the same pole, and the pole's unmatched incident comparisons feed back into the absolute-point budget.

## Literal small cases

There are 12 nonanchor comparisons at q=2 and three guard pentagons, so the bound gives a sharp maximum of one. At q=4 there are 160 comparisons. If a packing of 28 guards existed, its leave would attain 20 exactly. The inequalities force (c,b,l)=(3,16,1), with all comparisons of the remaining type covered. The code below branches on an undecided comparison: cover it by one incident guard or discard it against its type budget. The contradiction takes 11 visits in the printed ordering.

At q=3 there are 24 guard pentagons. Their literal indices split into three eight-guard blocks, each with no triple of pairwise compatible guards. Thus at most six guards can be packed; the same replay contains a disjoint six-guard witness. These small results do not presume a maximal packing of the large-q hypergraph, and the even-characteristic theorem does not claim its lower bound is attained for q≥4.

```js

function field(q) {
 if(q===4)return {add:(a,b)=>a^b,mul:(a,b)=>{let z=0; while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7}return z;}};
 return {add:(a,b)=>(a+b)%q,mul:(a,b)=>a*b%q};
}
function chart(q) {
 const {add,mul}=field(q), V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length, d=(u,v)=>u.reduce((s,x,i)=>add(s,mul(x,v[i])),0),a=V.map(u=>V.map(v=>!d(u,v))), A=a.map((r,i)=>r.flatMap((x,j)=>x&&i!==j?[j]:[])),abs=a.map((r,i)=>r[i]),hub=V.findIndex(v=>v.every(x=>x===1));
 const edges=[],idx=Array.from({length:n},()=>new Int32Array(n).fill(-1)),center=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!a[u][v]){idx[u][v]=idx[v][u]=edges.length;edges.push([u,v]);center.push(A[u].find(w=>a[v][w]));}
 const C=new Map;
 for(let i=0;i<edges.length;i++){const [u,v]=edges[i],w=center[i];for(const x of A[u])if(x!==w) for(const y of A[v])if(y!==w&&y!==x&&a[x][y]){
  const P=[u,w,v,y,x],E=P.map((z,j)=>idx[z][P[(j+2)%5]]).sort((a,b)=>a-b);if(E[0]>=0)C.set(E.join(),E);
 }}
 const H=[...C.values()],I=edges.map(()=>[]);H.forEach((e,i)=>e.forEach(v=>I[v].push(i)));return {n,edges,center,H,I,abs,hub};
}
function decide(t,target){
 const {edges,H,I,abs,hub}=t,n=edges.length,typ=edges.map(([u,v])=>abs[u]&&abs[v]?0:abs[u]||abs[v]?1:u===hub||v===hub?2:3);
 const cov=new Uint8Array(n), cnt=Int32Array.from(I.map(x=>x.length)),blocked=new Uint8Array(H.length),stack=[],omit=[],budget=[3,16,1,0];let calls=0;
 function set(i){cov[i]=1;for(const j of I[i])if(!blocked[j]++)for(const z of H[j])cnt[z]--;}
 function unset(i){cov[i]=0;for(const j of I[i])if(!--blocked[j])for(const z of H[j])cnt[z]++;}
 function rec(){
  if(++calls>4e6)throw Error("cap");
  if(stack.length===target)return true;
  let v=-1,p=Infinity;
  const left=budget.slice();
  for(let i=0;i<n;i++)if(!cov[i]){
    if(!cnt[i]){left[typ[i]]--;if(left[typ[i]]<0)return false;}
    else{const a=cnt[i]+(budget[typ[i]]>0?1:0);if(a<p){v=i;p=a;}}
  }
  if(v<0)return false;
  for(const h of I[v])if(!blocked[h]){
   for(const i of H[h])set(i);stack.push(h);if(rec())return true;stack.pop();for(const i of H[h])unset(i);
  }
  if(budget[typ[v]]>0){set(v);budget[typ[v]]--;omit.push(v);if(rec())return true;omit.pop();budget[typ[v]]++;unset(v);}
  return false;
 }
 const yes=rec();
 return {yes,calls,stack,omit,guards:H.length,covers:stack.map(i=>H[i].map(j=>edges[j]))};
}

const t2=chart(2),t3=chart(3),t4=chart(4);
const t3blocks=[[0,1,2,3,12,14,15,19],[4,5,6,7,20,21,22,23],[8,9,10,11,13,16,17,18]];
const disjoint=(x,y,t)=>t.H[x].every(i=>!t.H[y].includes(i));
if(new Set(t3blocks.flat()).size!==24)throw Error("not a partition");
for(const block of t3blocks)for(const x of block)for(const y of block)for(const z of block)
 if(x<y&&y<z&&disjoint(x,y,t3)&&disjoint(x,z,t3)&&disjoint(y,z,t3))throw Error("three compatible");
const witness=[0,3,4,8,11,20];
for(const x of witness)for(const y of witness)if(x<y&&!disjoint(x,y,t3))throw Error("wrong witness");
const r=decide(t4,28);if(r.yes||r.calls!==11)throw Error("strict q=4 leave");
const b4=[0,7,11,19,23,25,33,37,40,45,48,53,58,62,66,70,74,77,80,82,86,91,97];if(new Set(b4.flatMap(i=>t4.H[i])).size!==115)throw Error("q=4 lower witness");
console.log(t2.edges.length,t3.edges.length,t4.edges.length,t2.H.length,t3.H.length,t4.H.length,r.calls);

```
