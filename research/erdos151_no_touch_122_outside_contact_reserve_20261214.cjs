// Support atlas: Kaczynski; forced-chart replay: Euclid; labeled variants: Gauss; transverse cover: Hadamard.
// Route the nine-simple 48–50 cases to Hadamard's separately published exact lemma.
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
      for(let h=lo;h<=hi;h++)if(h+j<=122)rows.push({u,e,D,w,b,t,h,A,j});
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
let mn=Infinity,bad=[],eq=0;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  if(w===9&&F===19&&((b===29&&r.t===1)||(b===30&&r.t===2)))
   if(r.u!==30||r.e!==5||r.D!==9||r.j!==19)throw Error("reserve parameters");
  if(w===9&&F===19&&b===29&&r.t===1)continue;
  if(w===9&&F===19&&b===30&&r.t===2&&h===52)continue;
  const reserve=w===7&&b===29?3:
    w===9&&F===19&&b===30&&r.t===2?53-h:0;
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
    {const E=k===19?K.filter((_,j)=>i!==j):K,U=122-h-k-reserve;
    if(w===9&&k===19&&U>=48&&U<=50){eq++;continue;} const v=board(m,E,U,9)[0];mn=Math.min(mn,v);
    if(v<=0)bad.push([r,m,i,U,v]);}
}

const mixed=scans(122);

if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error("mixed");
for(const [r,m,i,U] of bad)if(r.A!==9||r.w!==7||r.j!==20||i!==0||U>51)throw Error("fallback shape");
if(bad.length!==72||eq!==80)throw Error("fallback counts");
const certificate=[511-3,511-17,511-48].map(mk=>packing(mk,K));
for(const [total,price] of certificate)if(price<=0||total<=51*price)throw Error("no certificate");
console.log(JSON.stringify({rows:rows.length,mixed,uniform_weight_fallbacks:bad.length,transverse_cover_fallbacks:eq,certificate}));


// Fractional packing of individual exchange variants. Floating point only finds a candidate;
// integer counts check it before any conclusion is used.
function packing(mk,edges){
 const M=Array.from({length:9},()=>Array(9).fill(-1));
 edges.forEach(([i,j],k)=>{M[i][j]=M[j][i]=k;});
 const port=new Map(),v=[];
 function row(id){if(!port.has(id))port.set(id,[]);return port.get(id);}
 const op=(a,b)=>100*Math.min(a,b)+Math.max(a,b);
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=b+1;d<9;d++){
   if(b===c||c===d)continue;
   const es=[M[a][b],M[b][c],M[c][d],M[d][a]];
   if(es.some(x=>x<0))continue;
   for(const r of [a,b,c,d])if(mk>>r&1){
     const R=[op(es[0],es[2]),op(es[1],es[3]),...es.filter(i=>!edges[i].includes(r)).map(i=>3000+9*i+r)];
     for(const i of R)row(i).push(v.length);
     v.push(R);
   }
 }
 const cols=v.length, R=[...port.values()],m=R.length,n=cols+m;
 const D=Array.from({length:m+1},()=>new Float64Array(n+1)),B=[];
 for(let i=0;i<m;i++){for(const j of R[i])D[i][j]=1; D[i][cols+i]=1;D[i][n]=1;B[i]=cols+i;}
 for(let j=0;j<cols;j++)D[m][j]=-1;
 const eps=1e-8;
 for(let it=0;;it++){
   if(it>10000)throw Error("pivot limit");
   let c=0;while(c<n&&D[m][c]>=-eps)c++;if(c===n)break;
   let b=-1;
   for(let i=0;i<m;i++)if(D[i][c]>eps){
     if(b===-1){b=i;continue;}
     const delta=D[i][n]/D[i][c]-D[b][n]/D[b][c];
     if(delta < -eps||(Math.abs(delta)<=eps&&B[i]<B[b]))b=i;
   }
   if(b===-1)throw Error("unbounded");
   const z=D[b][c];for(let j=0;j<=n;j++)D[b][j]/=z;
   for(let i=0;i<=m;i++)if(i!==b){
     const f=D[i][c];if(Math.abs(f)<1e-12)continue;
     for(let j=0;j<=n;j++)D[i][j]-=f*D[b][j];
   }
   B[b]=c;
 }
 const wt=v.map(()=>0);
 for(let i=0;i<m;i++)if(B[i]<cols)wt[B[i]]=Math.max(0,Math.round(60000*D[i][n]));
 let total=wt.reduce((a,b)=>a+b,0),price=Math.max(...R.map(ix=>ix.reduce((a,b)=>a+wt[b],0)));
 if(!Number.isSafeInteger(total)||!Number.isSafeInteger(price))throw Error("not exact");
 return [total,price];
}