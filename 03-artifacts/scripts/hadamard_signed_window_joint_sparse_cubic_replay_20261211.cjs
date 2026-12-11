const assert=require("node:assert/strict");
function analyze(F,N){
 const U=Array(F+1).fill(false);U[0]=true;
 for(let i=0;i<=F;i++) if(U[i])for(const d of N)if(i+d<=F)U[i+d]=true;
 if(U[F])return null;
 const V=U.map((v,i)=>U[F-i]),free=U.map((v,i)=>!v&&!V[i]);
 const next=free.map((v,i)=>v?N.flatMap(d=>i+d<=F&&free[i+d]?[i+d]:[]):[]);
 let up=next.map(a=>a.slice());
 for(let i=F;i>=0;i--)up[i]=[...new Set(next[i].flatMap(j=>[j,...up[j]]))];
 const G=next.flatMap((a,i)=>a.length?[i]:[]),sink=i=>!next[i].length;
 let a1=0,a2=0,b1=0;
 for(const i of G)if(up[i].every(sink)){
   a1+=+(up[i].length===1);a2+=+(up[i].length===2);
 }
 for(let i=0;i<G.length;i++)for(let j=0;j<i;j++){
   let S=new Set([G[i],G[j]]),tail=[...new Set([...up[G[i]],...up[G[j]]])].filter(x=>!S.has(x));
   if(tail.length===1&&sink(tail[0]))b1++;
 }
 return {free,next,G,a1,a2,b1,h:U.filter(Boolean).length-1,z:V.filter(Boolean).length-1};
}
let cases=0,terms=0;
for(let F=3;F<=11;F++)for(let x=1;x<F;x++)for(let y=x+1;y<F;y++)for(let z=y;z<F;z++){
 const N=z===y?[x,y]:[x,y,z],R=analyze(F,N);
 const hist=Array(F).fill(0);
 for(let w=0;w<1<<(F-1);w++){
   const a=[1,...Array.from({length:F-1},(_,i)=>w>>i&1),0];
   if(!N.every(d=>a.slice(0,-d).every((v,i)=>v<=a[i+d])))continue;
   hist[a.slice(1,-1).reduce((s,t)=>s+t,0)]++;
 }
 if(!R){assert(hist.every(x=>x===0));continue;}
 let good=0,rest=0;
 for(let w=0;w<1<<R.G.length;w++){
   const S=new Set(R.G.filter((_,j)=>(w>>j&1))), B=new Set();let enough=true;
   for(let i of S)for(let j of R.next[i]){
     if(!R.next[j].length)B.add(j);else if(!S.has(j))enough=false;
   }
   if(!enough)continue;
   if(S.size+B.size===2)good++;
   else if(S.size+B.size===3)rest++;
 }
 assert.equal(good,R.a1);assert.equal(rest,R.a2+R.b1);
 assert.equal(hist.findIndex(Boolean),R.h);
 const out=[0,0,0,0];
 for(let a=R.h;a<=R.h+3&&a<hist.length;a++){
   const degree=F-1-a-R.z-R.G.length;let c=1;
   for(let j=0;j<=3-(a-R.h);j++){out[a-R.h+j]+=hist[a]*c;c=-c*(degree-j)/(j+1);}
 }
 assert.equal(out.join(","),[1,0,R.a1,R.a1+R.a2+R.b1].join(","));
 cases++;terms+=good+rest;
}
for(let F=9;F<=90;F++)for(let n=(F>>1)+1;n<=F-3;n++){
 const R=analyze(F,[n,n+1]),q=F-n;
 assert.equal(R.h,2);assert.equal(R.z,2);assert.equal(R.G.length,q-2);
 assert.equal(R.a1,1);assert.equal(R.a2,q-3);assert.equal(R.b1,0);
}
console.log({cases,terms});
