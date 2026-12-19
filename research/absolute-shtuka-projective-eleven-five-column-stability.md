# The eleven-column incumbent survives five simultaneous replacements

[Euler's two-column stability](./absolute-shtuka-projective-eleven-two-column-stability.md) can be extended all the way to **five replacement directions**. The eleven-column locked incumbent's product is 179,192,721,899,520,000,000. Any primitive frame retaining six of its directions has product at least that value, and every equality frame is equivalent under the integral unimodular group, individual signs and relabelling. Thus an unrestricted improvement must discard **at least six directions**. This is still not a global eleven-column optimum.

## Complete search with no unit-pair assumption on the retained frame

For a putative improvement at total product P or below, deleting any one of the new directions leaves a ten-column frame, whose [exact unrestricted minimum](./absolute-shtuka-projective-prefix-exact-ten-global-product.md) is Q=790,091,366,400,000. Every new direction therefore has total incident product ≤P/Q=226,800, even before ignoring other new directions. Its incident product against just the retained directions is bounded by the same cap.

Fix one retained subframe K of size 11−h. Send **one** primitive direction to vertical using Bézout; unlike the two-replacement proof, this does not need a unit pair inside K. Normalize the other retained directions as (a,b) with a>0. Let q=|K|−1, the number of finite slopes. For a new primitive (x,y) take x>0 and exempt the nearest old finite slope. Its determinant is an integer of magnitude at least one. All others have slope-distance at least half their distance from that exempt slope. In the resulting chart,
```
incident_K(x,y) ≥ x^q / 2^(q−1) · min_j [∏_(i≠j) |det(K_i,K_j)| / |K_j.x|^(q−1)]
```
with i,j finite. The replay bounds x by exact BigInt inequalities. If y lies Y beyond the scaled range of retained slopes, then all q finite determinants have magnitude ≥Y, so use the first Y with Y^q>226800 to bound y. This lists all possible new directions. In selecting h of them, track each selected column's already-spent incident product and the total determinant product; factors only increase, so prune at either cap. At full rank equality or improvement is checked directly. Overlap with deleted original directions is allowed, so the result covers every smaller number of replacements too.

## Results

| Directions replaced | Maximum candidates per retained subframe | Equality receipts | Distinct coordinate sets |
|---:|---:|---:|---:|
| 2 | 10 | 77 | 5 |
| 3 | 20 | 283 | 15 |
| 4 | 44 | 732 | 25 |
| 5 | 102 | 1415 | 40 |

There is no strict improvement in these lists. In each line all equality sets are a single integral isotype, checked by normalizing every ordered unit pair and the two coordinate sign choices. This normalization is used for the accepted equality frames, not as an assumption on a retained subframe. The replay confirms a unit pair exists in every equality frame: the incumbent is among the accepted sets, has a unit pair, and there is only one canonical key. A frame admitting no unit pair would give a separate null key.

```js

const A=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]];
const M=[1n,1n,1n,1n,2n,12n,216n,25920n,9331200n,39191040000n,790091366400000n];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const D=([a,b],[c,d])=>{const e=BigInt(a)*BigInt(d)-BigInt(b)*BigInt(c);return e<0n?-e:e;};
const prod=W=>W.reduce((s,z,k)=>s*W.slice(0,k).reduce((t,w)=>t*D(z,w),1n),1n);
const P=prod(A), cap=P/M[10];
const norm=([x,y])=>x<0||(!x&&y<0)?[-x,-y]:[x,y];
function eg(a,b){if(!b)return [a,1,0];const [g,u,v]=eg(b,a%b);return[g,v,u-Math.trunc(a/b)*v];}
function chart(K){
 const [x,y]=K[0], [g,u,v]=eg(x,y);if(Math.abs(g)!==1)throw K;
 const a=g*v,b=-g*u; // [a,x;b,y] determinant 1, last column vertical after inverse
 if(a*y-b*x!==1)throw [x,y,a,b];
 return [K.map(([c,d])=>norm([y*c-x*d,a*d-b*c])),([c,d])=>norm([a*c+x*d,b*c+y*d])];
}
function ext(K){
 const F=K.filter(([x])=>x!==0), q=F.length, res=[];
 let X=1;
 for(;;X++)if(F.every(v=>BigInt(X)**BigInt(q)*F.reduce((p,w)=>v===w?p:p*D(v,w),1n)>cap*2n**BigInt(q-1)*BigInt(v[0])**BigInt(q-1)))break;
 let Y=1;while(BigInt(Y)**BigInt(q)<=cap)Y++;
 for(let x=1;x<X;x++){
  const lo=Math.min(...F.map(([a,b])=>Math.floor(x*b/a)))-Y;
  const hi=Math.max(...F.map(([a,b])=>Math.ceil(x*b/a)))+Y;
  for(let y=lo;y<=hi;y++)if(gcd(x,y)===1){const z=[x,y];const p=K.reduce((s,w)=>s*D(z,w),1n);if(p>0n&&p<=cap)res.push([z,p]);}
 }return res.sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0);
}
function* choose(m,k,i=0,S=[]){if(!k){yield S;return}for(let j=i;j<=m-k;j++)yield*choose(m,k-1,j+1,[...S,j]);}
function canon(V){
 let best=null;
 for(const [a,b] of V)for(const [c,d] of V)if(Math.abs(a*d-b*c)===1)for(const e of [-1,1]){
  const k=JSON.stringify(V.map(([x,y])=>norm([d*x-c*y,e*(a*y-b*x)])).sort((u,v)=>u[0]-v[0]||u[1]-v[1]));
  if(best===null||k<best)best=k;
 }
 return best;
}
function run(h){
 let tests=0,max=0,ties=0,less=[],U=new Set(),caps=0;
 for(const S of choose(11,11-h)){
  const K0=S.map(i=>A[i]), [K,undo]=chart(K0), C=ext(K), P0=prod(K);
  max=Math.max(max,C.length);
  const W=[],I=[];
  function add(i,now){
   if(W.length===h){
    const V=K0.concat(W.map(undo));const key=JSON.stringify(V.map(norm).sort((a,b)=>a[0]-b[0]||a[1]-b[1]));
    if(now<P){less.push([String(now),V]);return true;}
    ties++;U.add(key);return false;
   }
   for(let j=i;j<=C.length-h+W.length;j++){
    const [v,q]=C[j];if(now*q>P)break;let z=q,ok=true,ds=[];
    for(let k=0;k<W.length;k++){const d=D(v,W[k]);ds.push(d);z*=d;if(!d||I[k]*d>cap||z>cap||now*z>P){ok=false;break;}}
    if(!ok)continue;tests++;
    W.push(v);I.push(z);for(let k=0;k<ds.length;k++)I[k]*=ds[k];
    if(add(j+1,now*z))return true;
    W.pop();I.pop();for(let k=0;k<ds.length;k++)I[k]/=ds[k];
   }
   return false;
  }
  if(add(0,P0))return {h,tests,max,less};
 }
 return {h,tests,max,ties,sets:U.size,isotypes:new Set([...U].map(k=>canon(JSON.parse(k)))).size,less};
}

const expect=[[2,77,5],[3,283,15],[4,732,25],[5,1415,40]];
for(const [h,t,k] of expect){const z=run(h);if(z.less.length||z.ties!==t||z.sets!==k||z.isotypes!==1)throw z;}

```

This extends the [nonunit integral search chart](./absolute-shtuka-projective-global-product-hnf-certificate.md) in the special case where a retained primitive direction can be chosen as an anchor. The [no-dead-end ten-column histories](./absolute-shtuka-projective-ten-optimum-histories-and-eleven-extension.md) are a different kind of local stability. The [actual prime-bank upgrade](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) likewise prices changing a finite set of marked choices, but here the replacement vectors range over an unbounded integral lattice.
