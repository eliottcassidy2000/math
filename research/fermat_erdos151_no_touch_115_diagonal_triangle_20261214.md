# Erdős #151: 115 free edges in the degree-nine no-touch case

**If n≥40, maximum degree is nine, at most 115 edges lie in no triangle, and none meets a degree-nine vertex, the graph has a ten-set containing no ambient maximal clique of size at least two.** This closes the first equality case of the [114-edge triangle-forced atlas](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942). The marked-center and unrestricted cases are not covered, and the ten-set need not be a one-vertex extension.

## The obstruction is a complete 4×4 subgrid

The same numerical ledger and support classification from the 114 proof apply: enumerating at 115 gives the same 43 candidate rows. The nonusable-parent cases and the already excluded ordinary-outsider row use that proof unchanged. Rechecking all chart margins at 115 gives positive weight for every mixed chart and nonnegative weight for the nine-usable charts. The only zero-margin chart is the all-simple K_(4,5) minus one support, with h=48 crossing charges and 19 charged mate edges, leaving 48 free edges for 48 square exchanges. Labels for the missing support give 20 exhibits of the same equality.

At equality the price argument must be tight at every square and every blocker. A representative–representative edge can block only one square (the support graph is bipartite). Every representative–mate blocker has price at most one, and the ones targeting a mate on the five-parent side have price at most 3/4 with unit square mass split over all four mates. So no such blocker is available at equality. Every square includes two mates on that side, making it necessary to use a representative–representative blocker in every square. There are exactly 48 blockers left, so exactly one of the two opposite pairs of representatives is chosen in each square.

View the representatives as occupied cells in a four-by-five matrix, the supports as row-column incidences. Omit the column containing the missing cell. A complete four-by-four grid remains. In each 2×2 submatrix exactly one diagonal is now a chosen free edge. **No such choice can be triangle-free.** The finite certificate below uses 36 binary choices and 96 ternary clauses: a potential triangle consists of three cells with distinct rows and distinct columns. Its three pairs specify three distinct diagonal choices, never all allowed if the blocker graph is triangle-free. Unit propagation and binary splitting reject all assignments (489 recursive nodes, no assumed symmetry). Any triangle in the proposed blocker graph is impossible because its edges are supposed to lie in no triangle of the ambient graph. This closes the only equality chart.

The precise rectangular threshold for this diagonal model is four rows and four columns. If either width is at most two, no triangle is possible. With exactly three rows, orient the three row-pairs cyclically and put the columns in a linear order. In each rectangle choose the diagonal whose edge runs from the smaller column along the arrow of its row pair to the larger column. A triangle would force a strict cyclic chain of column inequalities, impossible. Transpose when there are three columns. Any full larger rectangle contains the forbidden complete 4×4. This is a geometric restriction on swapping compatibility, not a classification of hypothetical host graphs.

## Exact replay: diagonal obstruction

```js
function solveDiag(r,c,miss=[]){
 const V=[];for(let i=0;i<r;i++)for(let j=0;j<c;j++)if(!miss.includes(i*c+j))V.push(i*c+j);
 const k=(a,b)=>Math.min(a,b)*100+Math.max(a,b);const B=new Map(),opts=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let a=0;a<c;a++)for(let b=a+1;b<c;b++){const W=[i*c+a,i*c+b,j*c+a,j*c+b];if(W.some(v=>miss.includes(v)))continue;const v=opts.length;opts.push([[W[0],W[3]],[W[1],W[2]]]);B.set(k(W[0],W[3]),v+1);B.set(k(W[1],W[2]),-v-1);}
 const bad=[];for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)for(let c=b+1;c<V.length;c++){const x=B.get(k(V[a],V[b])),y=B.get(k(V[a],V[c])),z=B.get(k(V[b],V[c]));if(x&&y&&z)bad.push([-x,-y,-z]);}
 let nodes=0; const val=new Int8Array(opts.length+1);
 function dfs(z){nodes++;let n=val.length-1;while(true){let ch=0;for(const q of bad){let cnt=0,u=0,ok=false;for(const t of q){const v=val[Math.abs(t)];if(v===Math.sign(t)){ok=true;break;}if(!v){cnt++;u=t;}}if(ok)continue;if(!cnt){while(z.length){val[z.pop()]=0;}return null;}if(cnt===1){val[Math.abs(u)]=Math.sign(u);z.push(Math.abs(u));ch++;}}if(!ch)break;}
 let best=0,b=0,bd=0;const ss=new Float64Array(val.length*2);for(const q of bad){if(q.some(t=>val[Math.abs(t)]===Math.sign(t)))continue;let ns=q.filter(t=>!val[Math.abs(t)]);const c=ns.length===2?6:1;for(const t of ns)ss[2*Math.abs(t)+(t<0?1:0)]+=c;}
 for(let i=1;i<=n;i++)if(!val[i]&&ss[2*i]+ss[2*i+1]>b){b=ss[2*i]+ss[2*i+1];best=i;bd=ss[2*i]>=ss[2*i+1]?1:-1;}
 if(!best)return [...val];for(const s of [bd,-bd]){val[best]=s;const o=dfs([best]);if(o)return o;}while(z.length)val[z.pop()]=0;return null;}
 const sol=dfs([]);return{r,c,miss,n:opts.length,clauses:bad.length,nodes,sol:sol?opts.map((v,i)=>v[sol[i+1]===-1?1:0]):null};
}
const q=solveDiag(4,4,[]);
if(q.sol!==null||q.n!==36||q.clauses!==96||q.nodes!==489)throw Error(JSON.stringify(q));
```

## Exact replay: chart reduction at cap 115

The following is the 114-edge arithmetic replay run at cap 115, with its exact equality fingerprint substituted for the previous strict margin assertion.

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
let boundary=0;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
 {const v=board(m,k===19?K.filter((_,j)=>i!==j):K,115-h-k,9)[0];if(v<0)throw Error("negative margin");if(v===0){if(w!==9||b!==29||r.t!==1||h!==48||k!==19||m!==511)throw Error("wrong equality");boundary++;}}
}
if(boundary!==20)throw Error("equality count "+boundary);
const mixed=scans(115);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error(JSON.stringify(mixed));

```
