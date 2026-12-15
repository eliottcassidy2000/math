'use strict';

function fold(x) {return x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
function primeTape(lo,hi) {
  const a=new Uint8Array(hi-lo+1);
  for(let p=2;p*p<=hi;p++){
    let test=true;for(let k=2;k*k<=p;k++)if(!(p%k)){test=false;break;}
    if(!test)continue;
    for(let v=Math.max(p*p,Math.ceil(lo/p)*p);v<=hi;v+=p)a[v-lo]=1;
  }
  return [...a.keys()].filter(i=>!a[i]).map(i=>i+lo);
}
function optimize(b){
 const n=b.length,runs=[];
 for(let i=0;i<n;){if(!b[i]){i++;continue;}const a=i;while(i<n&&b[i])i++;runs.push([a,i-1,Math.max(...b.slice(a,i))]);}
 const d=[0],prev=[];
 for(let j=0;j<runs.length;j++){let best=Infinity,M=0,k=null;
  for(let i=j;i>=0;i--){M=Math.max(M,runs[i][2]);const goal=d[i]+(runs[j][1]-runs[i][0]+1)+M;if(goal<best){best=goal;k=[i,M];}}
  d.push(best);prev.push(k);
 }
 const g=Array(n).fill(0), blocks=[];
 for(let j=runs.length-1;j>=0;){const [i,M]=prev[j], a=runs[i][0], z=runs[j][1];g.fill(M,a,z+1);blocks.push([a,z,M]);j=i-1;}
 return {cost:d.at(-1),g,blocks:blocks.reverse()};
}
function compute(){
 const k=5418143,p=primeTape(93676000,94850000), b=p.indexOf(93688303);
 if(b<200||b+50000>=p.length)throw Error('short slice');
 let row=p;for(let t=0;t<161;t++)row=fold(row);
 const off=161-b, tape=Array.from({length:50065},(_,i)=>row[i-64-off]);
 const ans=[];
 for(const n of [16,512,4096,16384,50000]){
  const base=tape.slice(0,65+n),h=Array(base.length).fill(0);let r=base;
  const hot=[];
  for(let t=0;t<base.length&&r.length;t++){
   let seen=0;for(let i=0;i<r.length;i++)if(r[i]>4){h[t+i]=t+1;seen++;}
   if(!seen)break;hot.push(seen);r=fold(r);
  }
  const {cost,g,blocks}=optimize(h), bad=[];
  let v=base;for(let t=0;t<=hot.length;t++){
    for(let i=t;i<base.length;i++)if(t>=g[i]&&t<=Math.max(g[i],g[i-1]??0)&&v[i-t]>4)bad.push([i,t]);
    v=fold(v);
  }
  if(bad.length)throw Error(JSON.stringify(bad));
  ans.push({n,end:p[b+n],hot,baseHot:base.flatMap((v,i)=>v>4?[[i-64,v]]:[]),blocks:blocks.map(([i,j,z])=>[i-64,j-64,z]),cost});
 }
 return ans;
}
console.log(JSON.stringify(compute(),null,2));
if(process.argv.includes('--exhaustive')) console.log(function(){
let checked=0;
for(let n=1;n<=6;n++)for(let word=0;word<4**n;word++){
 const b=Array.from({length:n},(_,i)=>(word>>(2*i))&3);
 let best=Infinity;
 for(let w=0;w<4**n;w++){
  const g=Array.from({length:n},(_,i)=>(w>>(2*i))&3);
  if(g.some((x,i)=>x<b[i]))continue;
  const value=g.reduce((s,x,i)=>s+(x>0)+Math.max(0,(g[i-1]??0)-x),g.at(-1));
  best=Math.min(best,value);
 }
 if(optimize(b).cost!==best)throw Error('DP');checked++;
}
return checked;}());

function computeSecond(){
 const k=10655463,p=primeTape(191895000,193120000), b=p.indexOf(191913031);
 if(b<430||b+50000>=p.length)throw Error('short slice');
 let row=p;for(let t=0;t<172;t++)row=fold(row);
 const off=172-b, tape=Array.from({length:50257},(_,i)=>row[i-256-off]);
 const ans=[];
 for(const n of [128,512,4096,16384,50000]){
  const base=tape.slice(0,257+n),h=Array(base.length).fill(0);let r=base;
  const hot=[];
  for(let t=0;t<base.length&&r.length;t++){
   let seen=0;for(let i=0;i<r.length;i++)if(r[i]>4){h[t+i]=t+1;seen++;}
   if(!seen)break;hot.push(seen);r=fold(r);
  }
  const {cost,g,blocks}=optimize(h), bad=[];
  let v=base;for(let t=0;t<=hot.length;t++){
    for(let i=t;i<base.length;i++)if(t>=g[i]&&t<=Math.max(g[i],g[i-1]??0)&&v[i-t]>4)bad.push([i,t]);
    v=fold(v);
  }
  if(bad.length)throw Error(JSON.stringify(bad));
  ans.push({n,end:p[b+n],hot,baseHot:base.flatMap((v,i)=>v>4?[[i-256,v]]:[]),blocks:blocks.map(([i,j,z])=>[i-256,j-256,z]),cost});
 }
 return ans;
}
console.log(JSON.stringify(computeSecond(),null,2));


function mixedCollar(){
 const p=primeTape(191905000,191920000), k=p.indexOf(191913031);
 if(k<150||k+59>=p.length)throw Error("short collar");
 let row=p.slice(k+43-172,k+60);for(let t=0;t<172;t++)row=fold(row);
 if(String(row)!=="24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2")throw Error(JSON.stringify(row));
 const I=[1,3,5,7,8,9,10,11,15],count={},table=[10,6,2,2,6,2,6,2];
 function ap(x){while(x.length>1)x=fold(x);return x[0];}
 for(let m=0;m<512;m++){let x=row.slice();for(let i=0;i<I.length;i++)if(m>>i&1)x[I[i]]=4-x[I[i]];
 const actual=ap(x),z=table[(m&1)|((m>>1)&6)];
 if(actual!==z)throw Error(JSON.stringify({m,actual,z}));count[z]=(count[z]??0)+1;}
 const flat=row.map((v,i)=>i===0||i===16||v===6?v:0);
 if(ap(flat)!==2)throw Error("binary collar");
 return {ranks:[43,59],row,apex:ap(row),flatApex:ap(flat),count};
}
console.log(JSON.stringify(mixedCollar()));
