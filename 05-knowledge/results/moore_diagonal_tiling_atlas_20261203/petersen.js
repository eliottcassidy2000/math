
const V=Array.from({length:10},(_,i)=>i),pairs=[];
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)pairs.push([a,b]);
const e=V.flatMap(i=>V.filter(j=>i<j&&!pairs[i].some(x=>pairs[j].includes(x))).map(j=>[i,j]));
const bit=Array.from({length:10},()=>Array(10).fill(0));let k=0;
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)bit[i][j]=bit[j][i]=2**k++;
const set=new Set(),p=V.slice();
function per(t){if(t===10){let m=0;for(const [u,v] of e)m+=bit[p[u]][p[v]];set.add(m);return;}for(let i=t;i<10;i++){[p[t],p[i]]=[p[i],p[t]];per(t+1);[p[t],p[i]]=[p[i],p[t]];}}
per(1);
function board(n,m){const a=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>+(i<j)));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(Math.floor(m/bit[i][j])%2){a[i][j+1]=0;a[j+1][i]=1;}}return a;}
function canon(A){
let best=null, mult=0, calls=0;
const score=A.map(row=>row.reduce((s,x)=>s+x,0));
const levels=[...new Set(score)].sort((a,b)=>a-b).map(x=>score.flatMap((y,i)=>x===y?[i]:[]));
function visit(P){
 calls++;
 for(;;){
  const Q=[];
  for(const c of P){
   const m=new Map();
   for(const u of c){const k=P.map(v=>String.fromCharCode(32+v.reduce((s,v)=>s+A[u][v],0))).join("");if(!m.has(k))m.set(k,[]);m.get(k).push(u);}
   for(const k of [...m.keys()].sort())Q.push(m.get(k));
  }
  if(Q.length===P.length)break;P=Q;
 }
 const c=P.findIndex(x=>x.length>1);
 if(c<0){const w=P.flat();let x="";for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++)x+=A[w[i]][w[j]];
  if(best===null||x<best){best=x;mult=1;}else if(x===best)mult++;return;
 }
 for(const u of P[c])visit(P.slice(0,c).concat([[u],P[c].filter(v=>v!==u)],P.slice(c+1)));
}
visit(levels);
return {best,mult,calls,score:score.slice().sort((a,b)=>a-b).join(",")};
}
const iso=new Map(),scores=new Set();
let maxCalls=0;
for(const m of set){const a=board(10,m),c=canon(a);maxCalls=Math.max(maxCalls,c.calls);scores.add(c.score);const x=iso.get(c.best)??{count:0,aut:c.mult,m};if(x.aut!==c.mult)throw Error("autos");x.count++;iso.set(c.best,x);}
const hist={}, autos={}, colorh={};
function reflect(m){let x=0;for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(Math.floor(m/bit[i][j])%2)x+=bit[9-j][9-i];return x;}
for(const [k,x] of iso){hist[x.count]=(hist[x.count]??0)+1;autos[x.aut]=(autos[x.aut]??0)+1;
const op=canon(board(10,reflect(x.m))).best;
const key=(op===k?"SC":"C")+" "+x.count;colorh[key]=(colorh[key]??0)+1;
}
const largest=[...iso.values()].sort((a,b)=>b.count-a.count).slice(0,5);
console.log({matrices:set.size,classes:iso.size,scoreTypes:scores.size,hist,autos,colorh,maxCalls,largest});

const h=new Map();let lo=null,hi=null;const vals=new Set();
const N=11,F=(1<<N)-1;
let maxCompat=0;const examples=[];
const cell=new Uint32Array((1<<N)*N);
for(const x of iso.values()){
 const a=board(10,x.m);
 const out=a.map(row=>row.reduce((z,v,i)=>z|(v<<i),0));cell.fill(0);
 for(let i=0;i<N;i++)cell[(1<<i)*N+i]=1;
 for(let mask=1;mask<F;mask++){
   const row=mask*N;let have=mask;
   while(have){let b=have&-have;have^=b;let u=31-Math.clz32(b),v=cell[row+u];if(!v)continue;
     let cand=out[u]&~mask;while(cand){let c=cand&-cand;cand^=c;cell[(mask|c)*N+31-Math.clz32(c)]+=v;}
   }
 }
 const H=cell.slice(F*N).reduce((a,b)=>a+b,0);
 vals.add(H); if(!lo||H<lo.H)lo={H,...x};if(!hi||H>hi.H)hi={H,...x};
 if(x.count>=10)examples.push({H,c:x.count,m:x.m});
}
console.log({lo,hi,count:vals.size,examples});

if(set.size!==30240||iso.size!==22060||scores.size!==26||hist[12]!==2||maxCalls!==1||autos[1]!==22060||vals.size!==7261||lo.H!==38509||hi.H!==72681)throw Error("Petersen audit");
const sc=Object.entries(colorh).filter(([k])=>k.startsWith("SC ")).reduce((s,[k,v])=>s+v,0);
if(sc!==50)throw Error("self-converse");
