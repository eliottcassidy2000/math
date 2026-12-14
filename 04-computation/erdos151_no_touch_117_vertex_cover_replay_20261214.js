'use strict';
// The board/scans and ledger below are inherited from the 114 proof, commit c3cd790f.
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
      for(let h=lo;h<=hi;h++)if(h+j<=117)rows.push({u,e,D,w,b,t,h,A,j});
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



// New checks of the nine-simple 19-support obstruction.
function checkK44(){
 const choices=[],index=new Map(),N=16;
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)
 for(let c=0;c<4;c++)for(let d=c+1;d<4;d++){
   const i=choices.length;choices.push([a,b,c,d]);
   index.set((4*a+c)*N+4*b+d,[i,1]);
   index.set((4*a+d)*N+4*b+c,[i,-1]);
 }
 const tri=[],load=new Int16Array(36);
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){
  const q=[index.get(a*N+b),index.get(a*N+c),index.get(b*N+c)];
  if(q.every(Boolean)){tri.push(q);for(const [i] of q)load[i]++;}
 }
 const A=new Int8Array(36);
 let nodes=0;
 function dfs(A){
   nodes++;
   let changed;
   do{
    changed=false;
    for(const clause of tri){
      if(clause.some(([i,t])=>A[i]===-t))continue;
      const tail=clause.filter(([i])=>A[i]===0);
      if(!tail.length)return false;
      if(tail.length===1){const[i,t]=tail[0];A[i]=-t;changed=true;}
    }
   }while(changed);
   let best=-1;
   for(let i=0;i<36;i++)if(!A[i]&&(best<0||load[i]>load[best]))best=i;
   if(best<0)return true;
   for(const t of [1,-1]){const B=A.slice();B[best]=t;if(dfs(B))return true;}
   return false;
 }
 if(tri.length!==96||dfs(A)||nodes!==3995)throw Error('K44');
}
checkK44();
const exceptions=[];
for(let s=1;s<=48;s++){
 for(let r=Math.ceil(s/4);r<=s;r++)for(let c=Math.ceil(s/3);c<=s;c++)
  if(r*c>=s&&2*(r+c)<=s+2)exceptions.push([s,r,c]);
}
if(JSON.stringify(exceptions)!=='[[12,3,4]]')throw Error('exception arithmetic');
// A 51-blocker witness at the next budget in the square-only relaxation.
const packet='01111111101010100111010001110001111111101110001';let k0=0;const reps=[],blocks=[];
const omit=(a,b,c,d)=>a===0&&b===1&&c===1&&d===2;
for(let a=0;a<4;a++)for(let c=0;c<5;c++)if(a||c)reps.push(5*a+c);
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)
for(let c=0;c<5;c++)for(let d=c+1;d<5;d++){
 if(a===0&&c===0)continue;
 if(omit(a,b,c,d)){
   blocks.push([5*a+c,20+b],[5*a+d,24+c],[5*b+d,20+a],[5*b+c,24+d]);
 }else if(packet[k0++]==='1')blocks.push([5*a+c,5*b+d]);
 else blocks.push([5*a+d,5*b+c]);
}
if(k0!==47||blocks.length!==51)throw Error('witness count');
const G=Array.from({length:29},()=>new Set());
const add=(a,b)=>{G[a].add(b);G[b].add(a);};
for(const x of reps){const r=20+Math.floor(x/5),c=24+x%5;add(r,c);}
// Parent sites have separate labels; forced crossing plus blockers.
const all=Array.from({length:38},()=>new Set());
const link=(a,b)=>{all[a].add(b);all[b].add(a);};
for(const x of reps){link(x,29+Math.floor(x/5));link(x,33+x%5);}
for(let r=0;r<9;r++)link(20+r,29+r);
for(let i=20;i<29;i++)for(const j of G[i])if(i<j)link(i,j);
for(const [a,b] of blocks)link(a,b);
for(let a=0;a<29;a++){
 if(all[a].size>8)throw Error('witness degree');
 for(const b of all[a])for(const c of all[a])if(all[b].has(c))throw Error('witness triangle');
}
// Independently check coverage of every named square/mate exchange.
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=0;c<5;c++)for(let d=c+1;d<5;d++){
 if(a===0&&c===0)continue;
 const p=[5*a+c,5*a+d,5*b+c,5*b+d];
 for(const r of [20+a,20+b,24+c,24+d]){
  if(!all[p[0]].has(p[3])&&!all[p[1]].has(p[2])&&!p.some(x=>all[x].has(r)))throw Error('witness coverage');
 }
}

if(rows.length!==43)throw Error('ledger');
const K=Array.from({length:20},(_,i)=>[Math.floor(i/5),4+i%5]);
let nine=Infinity;
for(const row of rows)if(row.A===9){
 const {w,b,h,t}=row,F=b-9-t;
 if(w>=8&&F>20)continue;
 if(w===9&&b===28){if(h!==47||t!==0)throw Error('ordinary');continue;}
 const k=w===7?20:F;
 if(k===19&&w===9){if(117-h-k>50)throw Error('missing chart budget');continue;}
 if(k!==20)throw Error('nine parent shape');
 const discount=w===7&&b===29?3:0;
 for(let mask=0;mask<512;mask++)if(mask.toString(2).replaceAll('0','').length===w)
  nine=Math.min(nine,board(mask,K,117-h-k-discount,9)[0]);
}
const mixed=scans(117);
if(nine!==48||Object.keys(mixed).length!==8||Math.min(...Object.values(mixed).map(x=>x[0]))!==288)
 throw Error(JSON.stringify({nine,mixed}));
console.log('Verified: 117-edge theorem; exact 51-blocker minimum on the nine-simple missing-support chart.');
