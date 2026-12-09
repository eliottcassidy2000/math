'use strict';

const isq=x=>Number.isInteger(Math.sqrt(x));
function adj(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>j!==i&&isq(i+j+2)));}
function connect(n){
 const a=adj(n),deg=a.map(x=>x.length),delta=Math.min(...deg), anchors=[...Array(delta+1).keys()];
 const V=2*n, orig=Array.from({length:V},()=>[]),capacity=[],to=[];
 function edge(i,j,c){orig[i].push(to.length);to.push(j);capacity.push(c);orig[j].push(to.length);to.push(i);capacity.push(0);}
 for(let i=0;i<n;i++){edge(2*i,2*i+1,1);for(const j of a[i])edge(2*i+1,2*j,delta);}
 const cap=new Int16Array(capacity.length),pv=new Int32Array(V),q=new Int32Array(V);
 let checks=0,k=delta;
 for(const s of anchors)for(let t=0;t<n;t++){
  if(s===t||a[s].includes(t))continue;
  const start=2*s+1,end=2*t;cap.set(capacity);let count=0;
  for(;count<k;count++){
   pv.fill(-1);pv[start]=-2;q[0]=start;let tail=1;
   for(let head=0;head<tail&&pv[end]<0;head++){
    const v=q[head];for(const e of orig[v])if(cap[e]&&pv[to[e]]===-1){pv[to[e]]=e;q[tail++]=to[e];}
   }
   if(pv[end]===-1)break;
   for(let u=end;u!==start;){const e=pv[u];cap[e]--;cap[e^1]++;u=to[e^1];}
  }
  checks++;k=Math.min(k,count);
 }
 return {n,delta,k,checks,witness:deg.indexOf(delta)+1,newNeighbors:a[n-1].map(x=>x+1)};
}
for(const n of [15,16,17,25,32,64,253,254,255,256,257,258,259,260,280])console.log(JSON.stringify(connect(n)));
