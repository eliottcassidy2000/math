const gcd=(a,b)=>b?gcd(b,a%b):a;
const val=(n,p)=>n%p===0?1+val(n/p,p):0;
function graph(N,ps,h){
 const O=h.map(x=>N/gcd(N,x)), E=O.map((x,i)=>val(x,ps[i]));
 if([...new Set(ps)].some(p=>E.filter((_,i)=>ps[i]===p).sort((a,b)=>a-b).some((e,i)=>e!==i+1)))return false;
 const z=ps.map(()=>0);
 const dfs=i=>{
  if(z[i])return z[i]===2;
  z[i]=1;
  for(let j=0;j<ps.length;j++)if(ps[i]!==ps[j] && E[j]<=val(O[i],ps[j]) && !dfs(j))return false;
  z[i]=2;return true;
 };
 return ps.every((_,i)=>dfs(i));
}
function direct(N,ps,h){
 let x=[1,...Array(N-1).fill(0)];
 for(let a=0;a<ps.length;a++){
  const y=Array(N).fill(0);
  for(let i=0;i<N;i++)for(let j=0;j<ps[a];j++)y[(i+j*h[a])%N]+=x[i];
  x=y;
 }
 return x.every(k=>k===1);
}
const rows=[];
for(const ps of [[2,3],[2,2,2],[3,3],[2,2,3],[2,3,3],[2,3,5]]){
 const N=ps.reduce((a,b)=>a*b,1), h=ps.map(()=>0);let tested=0,valid=0;
 function go(i){
  if(i===ps.length){
    const a=graph(N,ps,h),b=direct(N,ps,h);
    if(a!==b)throw Error(JSON.stringify({N,h,a,b}));tested++;valid+=+a;return;
  }
  for(h[i]=0;h[i]<N;h[i]++)go(i+1);
 }
 go(0);rows.push({N,tested,valid});
}
const isolation=[];
for(const N of [8,12,18,30,36,60,210]){
 const specs=[];
 for(let p=2;p<=N;p++)if(N%p===0 && !Array.from({length:p-2},(_,i)=>i+2).some(q=>p%q===0))
  for(let e=1;e<=val(N,p);e++)specs.push([p,e]);
 const ps=specs.map(x=>x[0]);let isolated=0;
 for(let d=2;d<=N;d++)if(N%d===0){
  const chosen=specs.flatMap(([p,e],i)=>val(d,p)>0&&e===val(N,p)-val(d,p)+1?[i]:[]);
  const h=specs.map(([p,e])=>N/p**e);
  for(let j=0;j<chosen.length;j++){
   const [q,f]=specs[chosen[(j+1)%chosen.length]];
   h[chosen[j]]=chosen.length===1?0:h[chosen[j]]/q**f;
  }
  for(let k=1;k<N;k++){
   const survives=h.every((a,i)=>N/gcd(N,k*a)!==ps[i]);
   if(survives!==(N/gcd(N,k)===d))throw Error(JSON.stringify({N,d,k,h}));
  }
  isolated++;
 }
 isolation.push({N,isolated});
}
console.log(JSON.stringify({rows,isolation},null,2));
