import assert from 'node:assert/strict';
function allBanks(n,E,d){
 const cut=Array.from({length:(1<<n)-1},(_,i)=>E.map(([u,v])=>+(((i+1)>>u&1)!==((i+1)>>v&1))));
 const out=[],x=[];
 function go(i,L){
  if(i===E.length){if(cut.every(R=>R.reduce((s,z,j)=>s+z*x[j],0)>=d))out.push([L,x.slice()]);return;}
  for(let t=0;t<=d;t++){x[i]=t;go(i+1,L+t);}
 }
 go(0,0);return out;
}
function maximum(e,N){
 const g=Array.from({length:N},()=>[]);
 for(const [a,b] of e){g[a].push(b);g[b].push(a);}
 function f(s){if(!s)return 0;const i=31-Math.clz32(s&-s),t=s^(1<<i);let v=f(t);
  for(const j of g[i])if(t>>j&1)v=Math.max(v,1+f(t^(1<<j)));return v;}
 return f((1<<N)-1);
}
let tests=0;
for(const d of [2,3,4])for(let n=1;n<=3;n++){
 const pair=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pair.push([i,j]);
 for(let bits=0;bits<1<<pair.length;bits++){
  const edges=pair.filter((_,j)=>bits>>j&1),E=[...edges,...Array.from({length:n},(_,i)=>[i,n])];
  const banks=allBanks(n,E,d);
  for(let mask=0;mask<4**n;mask++){
   const C=[],V=[],R=[],cap=[];
   for(let i=0;i<n;i++){const t=Math.floor(mask/4**i)%4;cap[i]=t===3?Math.max(0,d-2):t===0?0:d+t-2;if(t===0||t===3)V.push(i);else C.push(i);if(t===1)R.push(i);}
   const full=Math.min(...banks.map(([L,x])=>L-cap.reduce((s,c,i)=>s+Math.min(c,x[edges.length+i]),0)));
   const F=edges.filter(([u,v])=>V.includes(u)&&V.includes(v)).map(([u,v])=>[V.indexOf(u),V.indexOf(v)]);
   const G=[...F,...V.map((_,i)=>[i,V.length])],base=allBanks(V.length,G,d);
   let pred=Infinity;
   for(const [L,x] of base){
    const K=[];let k=R.length;
    const has=(u,v)=>edges.some(([a,b])=>a===u&&b===v||b===u&&a===v);
    for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)if(has(R[i],R[j]))K.push([i,j]);
    for(let i=0;i<V.length;i++)for(let t=0;t<Math.max(0,x[F.length+i]-cap[V[i]]);t++){
     for(let j=0;j<R.length;j++)if(has(R[j],V[i]))K.push([j,k]);k++;
    }
    pred=Math.min(pred,L-V.reduce((p,v,i)=>p+Math.min(cap[v],x[F.length+i]),0)+R.length-maximum(K,k));
   }
   assert.equal(full,pred);tests++;
  }
 }
}
console.log({tests});