# Absolute whole-page bounds and sparse torus-edge bounds on seven labels

These are two different fault models. In the first, a selected triangulation makes all five triangle reads mandatory (deduplicated against other charts and the seven Fano lines). In the second, read any subset of the 21 physical edges, given that true reports have zero face sums. A corrupted physical edge can affect several triangle sums and is not a corrupted triangle report.

## 1. Extra heptagon charts cannot improve either read minimum

The sharp physical counts are **18 for one erasure and 23 for two**, no matter how many distinct triangulations are allowed. The [four-chart bounds and witnesses](https://github.com/eliottcassidy2000/math/blob/e0db18b21b4293db86e3eea1a4c86a69b6d22e86/research/fano-heptagon-four-charts-sharp-erasure-recovery.md) supply attainment. To exclude improvements, begin with each Fano block and adjoin whole triangulation masks in every possible order, merging equal unions. Union size increases monotonically, so prune after 22. Quotient the 30 Fano systems by the dihedral group of the polygon (not by all label permutations); the three representatives are given below.

The 35 possible triangle rows live in the 15-dimensional cycle space of K7. At rank 15, dependencies among the selected rows are a parity-check matrix for their output code. Its column at a read position is that read's dependency signature: zero allows a one-coordinate difference, and two equal signatures allow a two-coordinate difference. For one erasure the candidate sizes are 16 and 17 by rank; for two erasures we need at least 21, as every physical edge gives a non-cut flip and occurs in at least three reads. All candidate masks fail.

| Representative index | Union masks of size 16 | 17 | 21 | 22 |
|---|---:|---:|---:|---:|
| 1 | 4171 | 10044 | 176502 | 274598 |
| 2 | 3610 | 8730 | 153540 | 238521 |
| 3 | 3080 | 7546 | 136061 | 209503 |

This is a whole-page result, not a claim about selecting arbitrary individual triangles from the union of as many charts as desired.

## 2. Sparse physical-edge observer for the Paley torus

Inspect the [dual-flow construction and minimum distance six](https://github.com/eliottcassidy2000/math/blob/5160624691a31c930a388e1bf0b788b7f83e67c6/research/ramanujan-paley-torus-shared-edge-syndrome-sharp-distance-six.md). For a fixed bank, its relative distance is the minimum number of **retained** edges on a simple dual cycle of nonzero winding. To see the lower bound, take the support of a closed difference, select a forest of that dual support and write the flow as a sum of fundamental simple cycles with coefficients in the report group, by eliminating each off-forest edge. If the winding of the flow is nonzero, at least one cycle in this support has nonzero winding. For equality, a minimizing cycle carries a constant nonzero coefficient with signs according to its orientation. All nonzero integral winding pairs occurring among the simple cycles here are primitive (checked in the same census), so the equality witness works over every nontrivial abelian report group. Distance at least 2t+s+1 is then necessary and sufficient for t wrong and s erased retained edge values. This recovers the periods, not necessarily every gauge edge value.

| Required distance | Minimum retained edges | Number of optimal banks | Number if only shortest nongauge cycles are tested |
|---:|---:|---:|---:|
| 1 | 5 | 42 | 126 |
| 2 | 8 | 126 | 147 |
| 3 | 12 | 140 | 210 |
| 4 | 15 | 63 | 63 |
| 5 | 19 | 21 | 21 |
| 6 | 21 | 1 | 1 |

In particular **12 physical edges are necessary and sufficient to correct one wrong edge**, and 21 nongauge hexagons give the same minimum but falsely accept 70 additional minimum-size banks. A concrete optimal omission set at distance three is 01, 02, 04, 12, 14, 15, 23, 24, 34. This is not the same optimization as erasing whole triangulations.

Archive draws that motivated the search: [ramified Pisano attachment](https://github.com/eliottcassidy2000/math/commit/94f5716c76a1056590bd70acd8cefc15f41654f2) separates physical marks from gluing orbits; [Sylvester/Ostrowski covering](https://github.com/eliottcassidy2000/math/commit/61d507d4d28b2d03b9aa93b1b8ac8f1095caec39) distinguishes attaining the greedy size from classifying optimal covers; [Jacobian chart residual fibres](https://github.com/eliottcassidy2000/math/commit/5a6871e50553087f4e868c36a25ca90d89a448c4) prompted explicitly tracking rank-preserving masks instead of assuming local rank sufficient.

## Replay 1 (whole-page union)
```js
const id=Array.from({length:7},()=>Array(7));let nb=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)id[i][j]=id[j][i]=1<<nb++;
const mask=([i,j,k])=>id[i][j]|id[j][k]|id[k][i];
function tri(a,b){if(b-a<=1)return [[]];let r=[];for(let k=a+1;k<b;k++)for(const x of tri(a,k))for(const y of tri(k,b))r.push([[a,k,b],...x,...y]);return r;}
function* pp(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const q of pp(a.filter((_,j)=>i!==j)))yield[a[i],...q];}
const C=tri(0,6),tr=C.map(t=>t.map(mask)); const seen=new Set(), F=[];
for(const p of pp([1,2,3,4,5,6,7])){let a=[],L=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)if(!(p[i]^p[j]^p[k])){L.push([i,j,k]);a.push(mask([i,j,k]));}let s=a.join();if(!seen.has(s)){seen.add(s);F.push({a,L,p});}}
const t=new Int32Array(21);
function r(a,e=-1,f=-1){t.fill(0);let k=0;for(let i=0;i<a.length;i++)if(i!==e&&i!==f){let x=a[i];while(x){let j=31-Math.clz32(x);if(t[j])x^=t[j];else{t[j]=x;k++;break;}}}return k;}

const kinds=Array.from(new Set(tr.flat())).sort((a,b)=>a-b), logs=kinds.map((_,i)=>1n<<BigInt(i)), idx=new Map(kinds.map((x,i)=>[x,i]));
const pack=a=>a.reduce((z,x)=>z|logs[idx.get(x)],0n);
const T=tr.map(pack), pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n};
function sd(a){
 let h=[],bp=new Int32Array(21), bc=new Int32Array(21),r=0;
 for(let i=0;i<a.length;i++){
   let x=a[i],y=1<<i;
   while(x){let p=31-Math.clz32(x);if(bp[p]){x^=bp[p];y^=bc[p];}else{bp[p]=x;bc[p]=y;r++;break;}}
   if(!x)h.push(y);
 }
 if(r!==15)return 0;
 const seen=new Set(); let dup=false;
 for(let i=0;i<a.length;i++){let sig=0;h.forEach((z,j)=>{if(z&(1<<i))sig|=1<<j});if(!sig)return 1;if(seen.has(sig))dup=true;seen.add(sig);}
 return dup?2:3;
}
const fseen=new Set(),report=[];
for(let q=0;q<F.length;q++){
 const f=F[q], k=f.L.map(a=>a.join('')).sort().join(' ');
 if(fseen.has(k))continue;
 for(const eps of [-1,1])for(let k=0;k<7;k++)fseen.add(f.L.map(a=>a.map(x=>(eps*x+k+7)%7).sort().join('')).sort().join(' '));
 const root=pack(f.a), found=[0,0,0,0], size=[0,0,0,0], hist={}, V=new Set(), W=[];
 function dfs(A,n,seq){
   if(V.has(A))return; V.add(A); hist[n]=(hist[n]||0)+1;
   if(n>=16&&(n<=17||n>=21)){
      let m=kinds.filter((_,i)=>(A&logs[i])!==0n);
      let d=sd(m);
      if(n<=17&&d>=2){found[2]++;if(!size[2]||n<size[2])size[2]=n,W[2]=seq;}
      if(n>=21&&d>=3){found[3]++;if(!size[3]||n<size[3])size[3]=n,W[3]=seq;}
   }
   for(let i=0;i<T.length;i++){const t=T[i]&~A;if(!t)continue;const nn=n+pc(t);if(nn<=22)dfs(T[i]|A,nn,[...seq,i]);}
 }
 dfs(root,7,[]);report.push({f:f.L,hist,found,size,W});console.log(report.at(-1));
}

```

## Replay 2 (sparse edge bank)
```js
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}

const T=[V(0,1,2),V(0,2,4)], C=[];
function work(root,P,L,u){
 for(const [v,e] of adj[u]){
   if(v===root&&P.length>=3&&P[1]<u){let l=[...L,e], w=T.map(t=>l.reduce((a,h,i)=>a+t[h]*s[P[i]]*f[P[i]][h],0)); if(w.some(x=>x)) C.push({m:l.reduce((z,h)=>z|(1<<h),0),l,w});}
   else if(v>root&&!P.includes(v))work(root,[...P,v],[...L,e],v);
 }
}
for(let u=0;u<14;u++)work(u,[u],[],u);
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a); if(C.some(c=>gcd(...c.w)!==1))throw Error('nonprimitive winding');
let res=[];
for(const d of [1,2,3,4,5,6]){
 let nmax=0,W=0,cnt=0,H={}; const order=C.slice().sort((a,b)=>a.l.length-b.l.length);
 for(let m=0;m<(1<<21);m++){const n=pc(m);if(n<nmax)continue;if(order.some(o=>o.l.length-pc(m&o.m)<d))continue;if(n>nmax){nmax=n;cnt=0;W=m;}cnt++;}
 res.push({d,nmax,cnt,omit:E.filter((_,i)=>W&(1<<i))});console.log(res.at(-1));
}
let hist={}; for(const c of C)hist[c.l.length+":"+c.w.join()]=(hist[c.l.length+":"+c.w.join()]||0)+1;
console.log(hist);
```
For the shortest-only count, filter the cycle list to length six before testing the masks.
