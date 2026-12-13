"use strict";
const ok=(b,m)=>{if(!b)throw Error(String(m));};
function test(){
let tested=0,two=0;
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const key=new Map(E.map(([i,j],z)=>[i*n+j,z])), triangles=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
  triangles.push([key.get(i*n+j),key.get(i*n+k),key.get(j*n+k)]);
 for(let m=1;m<1<<E.length;m++){
  const T=triangles.filter(T=>T.every(i=>m>>i&1)), d=Array(E.length).fill(0);
  for(const t of T)for(const e of t)d[e]++;
  if(d.some((x,i)=>m>>i&1&&!x))continue;
  const D=Math.max(...d);if(D<2)continue;
  const S=d.flatMap((x,i)=>x===D?[i]:[]), live=new Set(S);
  const rows=d.map((x,e)=>new Set(x!==D?[]:[e]));
  const weights=d.map(x=>x?60:0);
  for(const t of T)for(const e of t)for(const f of t)if(f!==e){weights[e]+=60/d[f];if(d[f]===D)rows[e].add(f);}
  const K=2*D+1;
  ok(S.every(e=>rows.filter(row=>row.has(e)).length===K),"neighborhood cover count");
  ok(weights.reduce((s,x)=>s+x,0)===180*d.filter(Boolean).length,"weight conservation");
  const H=Array.from({length:K+1},(_,j)=>Array.from({length:j},(_,i)=>1/(i+1)).reduce((a,b)=>a+b,0));
  const bound=weights.reduce((x,w,i)=>x+w*H[rows[i].size],0)/K;
  const removed=new Set;
  while(live.size){
    let best=-1,cnt=0;
    for(let j=0;j<rows.length;j++){
      const k=[...rows[j]].filter(e=>live.has(e)).length;
      if(k&&(best<0||weights[j]*cnt<weights[best]*k)){best=j;cnt=k;}
    }
    ok(best>=0,"cover");removed.add(best);for(const e of rows[best])live.delete(e);
  }
  const w=[...removed].reduce((a,i)=>a+weights[i],0);
  ok(w<=bound+1e-6,"harmonic local bound");
  const e2=new Set(T.filter(t=>t.every(e=>!removed.has(e))).flat());
  const b=Array(E.length).fill(0);for(const t of T)if(t.every(e=>e2.has(e)))for(const e of t)b[e]++;
  ok([...e2].every(e=>b[e]>=1&&b[e]<D),"ordinary graph repair");
  ok(d.filter(Boolean).length-e2.size<=w/60,"loss");
  tested++;
  if(D===2){
   two++;
   const L=T.map((u,i)=>T.flatMap((v,j)=>i!==j&&u.filter(e=>v.includes(e)).length===1?[j]:[]));
   const all=1<<T.length;let best=0;
   for(let z=0;z<all;z++){
    if(!L.every((J,i)=>z>>i&1?J.every(j=>!(z>>j&1)):J.length!==3||J.some(j=>!(z>>j&1))))continue;
    let a=0;for(let q=z;q;q&=q-1)a++;
    best=Math.max(best,a);
   }
   ok(best*4>=T.length,"dynamic four-class condition");
  }
 }
}
return {tested,two};
}
console.log(test());