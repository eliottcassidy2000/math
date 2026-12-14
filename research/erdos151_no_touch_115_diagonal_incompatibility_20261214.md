# Erdős #151: the degree-nine no-touch bound rises to 115

**Restricted theorem.** Every graph on at least 40 vertices with maximum degree nine, at most 115 edges in no triangle, and none of those edges incident to a degree-nine vertex, contains a ten-set avoiding every ambient maximal clique of size at least two. This does not settle the marked case or the unrestricted conjecture.

I use [Euclid's 114-edge reduction and forced triangle pricing](https://github.com/eliottcassidy2000/math/blob/c3cd790fdf1b653d209543c19328c82ec716b942/research/erdos151_no_touch_114_triangle_forced_blockers_20261214.md), which builds on [Kaczynski's support atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md). The same 43 ledger rows survive at 115. Substitute 115 in the weighted replay and retain the earlier ordinary-outsider exclusion. All eight mixed chart families clear and the other nine-usable rows have positive margin. The one equality type has nine simple mates, crossing cost 48, and 19 charged supports. Its support chart is `K_(4,5)−e`, with 48 squares and 48 uncharged slots.

## Equality forces a triangle-free diagonal selection

Each square gives four variants, one per simple mate; count each with weight one. A blocker between representatives covers all four variants of at most one square, because the chart is bipartite. A blocker between a representative and a mate covers at most four variants: the two left parents (the four-site part) can have up to four other common neighbors after the chosen right endpoint is removed, and for a right mate the corresponding cap is three. Thus to cover 192 variants with 48 slots all blockers must individually attain price four, and none may overlap in the variants they block. In particular, no right mate can be blocked by a mate–representative pair. In each square the two right-mate variants therefore require a representative–representative blocker. It follows that the 48 edges are exactly one of the two diagonals of each square.

The 19 representatives are distinct. Each already has two incident free edges to its parents. Because no free edge touches a degree-nine vertex, a representative has at most six selected diagonal edges. Also no selected diagonal lies in a triangle of selected edges. The critical finite problem is now a Boolean rectangle problem: choose one diagonal per existing 2-by-2 rectangle of a four-by-five board with one removed cell, avoiding any triangle and ensuring degree at most six on all occupied cells.

The replay enumerates the 48 rectangles and all 132 possible prohibited triples of selections. At each step it propagates the last unset literal of a potential triangle when the other two are selected, and prohibits every still-open incidence at a vertex already of degree six. If propagation does not decide the branch, it tries both choices of a remaining rectangle. The search visits 15,557 nodes and proves there is no selection. Every pruning rule is a necessary condition, and no external solver or floating-point feasibility test is used. Some triangles in the full host may be absent from these constraints; the constraints used here already suffice. Cap 116 is not claimed.

This turns an equality in the [marked variant bound](https://github.com/eliottcassidy2000/math/blob/b7680c2892b38f6864f7f719c2cc70852aa649b1/research/erdos151_no_touch_112_marked_square_variants_20261214.md) into an incompatibility between different diagonal choices, rather than requiring a better individual price.

## Exact JavaScript replay

The first portion is Euclid's ledger and chart replay with the only unresolved case routed to the new final check. The constant 1e9 in the inherited checker signifies that forced edges already exclude the chart.

```js
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)if(h+j<=115)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function board(mk,E,limit,U=8){
const simple=i=>!!(mk>>i&1);
const M=Array.from({length:9},()=>Array(9).fill(-1));
E.forEach(([a,b],i)=>M[a][b]=M[b][a]=i);
const N=18+E.length;
const A=Array.from({length:N},()=>new Uint8Array(N)),D=new Int8Array(N);
const edge=(a,b)=>{if(!A[a][b]){A[a][b]=A[b][a]=1;D[a]++;D[b]++;}};

for(let i=0;i<E.length;i++){const[a,b]=E[i];edge(a,18+i);edge(b,18+i);
 if(a<U&&b<U&&(simple(a)||simple(b))&& (mk!==127 || (a<7&&b<7)))edge(9+a,9+b);
}
for(let a=0;a<9;a++)if(simple(a))edge(a,9+a);

let newForced=0;
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++)
 if(M[a][b]>=0&&M[a][c]>=0&&M[b][c]>=0)
 for(const [r,i] of [[a,M[b][c]],[b,M[a][c]],[c,M[a][b]]])
 if(simple(r)&&!A[9+r][18+i]){edge(9+r,18+i);newForced++;}
const common=(a,b)=>A[a].some((x,i)=>x&&A[b][i]);
for(let a=9;a<N;a++){if(D[a]>8)return [1e9];for(let b=a+1;b<N;b++)if(A[a][b]&&common(a,b))return [1e9];}
limit-=newForced;
if(limit<0)return [1e9];
const possible=(a,b)=>!A[a][b]&&D[a]<8&&D[b]<8&&!common(a,b);
let best=-1e9;const cyc=[];
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=b+1;d<9;d++)if(b!==c&&d!==c&&M[a][b]>=0&&M[b][c]>=0&&M[c][d]>=0&&M[d][a]>=0)cyc.push([[a,b,c,d],[M[a][b],M[b][c],M[c][d],M[d][a]]]);
for(const w of [[48,48,48],[48,36,24],[48,48,24],[48,48,12],[48,36,12],[48,24,12]]){
const bill=new Map();let tot=0;
const add=(a,b,k)=>{if(!possible(a,b))return;const key=N*Math.min(a,b)+Math.max(a,b);bill.set(key,(bill.get(key)||0)+k);};
for(const [vs,es] of cyc){
const R=vs.filter(simple).filter(r=>!es.some(i=>A[r+9][18+i]));if(!R.length)continue;
const p=es.map(i=>18+i),z=w[4-vs.filter(simple).length];
tot+=z;
add(p[0],p[2],z);add(p[1],p[3],z);
for(const r of R)for(let i=0;i<4;i++)if(!E[es[i]].includes(r))add(9+r,p[i],z/R.length);
}
best=Math.max(best,tot-[...bill.values()].sort((a,b)=>b-a).slice(0,limit).reduce((a,b)=>a+b,0));
}
return [best];
}function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={};
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U,typ);
   if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 for(let d=0;d<=1;d++)for(let l=5-d;l<=6-d;l++)for(let k=l;k<=6-d;k++){
 let z=l+k+d;if(z+d<11||z+d>12)continue;
 let m=23-z;if(m>12)continue;
 for(let a=1;a<=3;a++) {
 let b=7-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(7))if(L.length===l)for(const R of sets(7))if(R.length===k){
 let p=[...base,...L.map(i=>[i,7]),...R.map(i=>[i,8])];if(d)p.push([7,8]);
 if(Array.from({length:7},(_,i)=>p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
 accept([7,d,l,k,m].join("/"),p,cap-53-m,7);
 }
 }
 }
 }

 for(const [w,E,h,maxD] of [[8,21,51,6],[8,22,52,6],[7,21,50,5],[7,22,52,6]])
 for(let m=E-maxD;m<=16;m++)for(let a=1;a<=4;a++) {
 let b=8-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(8))if(L.length===E-m){
 let p=[...base,...L.map(i=>[i,8])];
 for(let ns=w===7?0:8;ns<=(w===7?7:8);ns++){
  const mk=w===7?255^(1<<ns):255;
  if(Array.from({length:8},(_,i)=>i===ns?0:p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
  let key=[w,E,h,m].join("/");
  let val=board(mk,p,cap-h-m-(w===7&&E===21?5:0));
  if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 }
 }
 }
 return mins;
}


if(rows.length!==43)throw Error("ledger");
const K=Array.from({length:20},(_,i)=>[Math.floor(i/5),4+i%5]);
let mn=Infinity;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(w===9&&h===48&&k===19)continue;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
    mn=Math.min(mn,board(m,k===19?K.filter((_,j)=>i!==j):K,115-h-k,9)[0]);
}
if(!(mn>0))throw Error("nine-parent margin "+mn);
const mixed=scans(115);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error(JSON.stringify(mixed));
const critical=(()=>{
const E=[];for(let a=0;a<4;a++)for(let b=4;b<9;b++)if(a||b!==4)E.push([a,b]);
const V=E.map(([i,j],k)=>[i,j,k]);const P=(i,j)=>40*Math.min(i,j)+Math.max(i,j);const I=new Map,S=[];
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let x=4;x<9;x++)for(let y=x+1;y<9;y++){
 let p=[[a,x],[b,y],[a,y],[b,x]].map(([r,c])=>E.findIndex(([i,j])=>r===i&&c===j));
 if(p.some(i=>i<0))continue; const q=S.push([p.slice(0,2),p.slice(2)])-1;
 for(const t of [0,1])I.set(P(...S[q][t]),2*q+t);
}
const C=[];for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++){
 const v=[I.get(P(i,j)),I.get(P(i,k)),I.get(P(j,k))];if(v.every(x=>x!==undefined))C.push(v);}
const D=E.map((_,i)=>S.flatMap((o,j)=>o.flatMap((v,k)=>v.includes(i)?[2*j+k]:[])));
const hits=S.map((_,j)=>C.reduce((n,c)=>n+ +(c.some(x=>x>>1===j)),0));
let nodes=0;
function search(X){
 nodes++;
 let change=true;
 const get=i=>X[i>>1]<0?-1: +(X[i>>1]===(i&1));
 const set=(i,v)=>{X[i>>1]=(i&1)^ (1-v);change=true;};
 while(change){change=false;
 for(const a of C){ const q=a.map(get);if(q.includes(0))continue;const u=q.indexOf(-1);if(u<0)return null;if(u===q.lastIndexOf(-1))set(a[u],0); }
 for(const a of D){const vals=a.map(get),count=vals.filter(x=>x===1).length;if(count>6)return null;if(count===6)for(let i=0;i<a.length;i++)if(vals[i]<0)set(a[i],0);}
 }
 let j=-1, v=-1,deg=D.map(a=>a.filter(i=>get(i)===1).length);
 for(let i=0;i<X.length;i++)if(X[i]<0){const k=hits[i]+0.05*S[i].flat().reduce((s,x)=>s+deg[x]**2,0);if(k>v){j=i;v=k;}}
 if(j<0)return X;
 let ds=S[j].map(a=>a.reduce((s,i)=>s+deg[i]**2,0)),f= +(ds[1]<ds[0]);
 for(let x of [f,1-f]){let Y=X.slice();Y[j]=x;let W=search(Y);if(W)return W;}
 return null;
}
let ans=search(new Int8Array(S.length).fill(-1));
return {S,C,D,ans:ans&&Array.from(ans),nodes,E};
})();
if(critical.S.length!==48||critical.C.length!==132||critical.ans!==null)throw Error("critical");
console.log(rows.length, mn, mixed, critical.nodes);



```
