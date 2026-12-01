
"use strict";
function verifier(B,f,m,words,edges){
 const assert=(x,s)=>{if(!x)throw Error(s)};
 const N=words.length,lists=words.map(()=>[]);
 for(const [x,y] of edges){assert(x!==y&&x>=0&&y>=0&&x<N&&y<N,"edge bounds");lists[x].push(y);lists[y].push(x);}
 const U=words.map((w,x)=>{
  assert(w.length===f&&w.every(z=>Number.isInteger(z)&&z>=0&&z<m),"word");
  const u=new Set(w.map((z,i)=>i*m+z));
  for(let i=0;i<f;i++)for(const v of B[w[i]+i*m]){
   assert(!u.has(v),"duplicate old boundary route");u.add(v);
  }
  return u;
 });
 for(let x=0;x<N;x++){
  assert(new Set(lists[x]).size===lists[x].length,"duplicate edge");
  const used=new Set(U[x]);
  for(const y of lists[x])for(let i=0;i<f;i++){
   const v=words[y][i]+i*m; assert(!used.has(v),"occupied or duplicate new boundary slot");used.add(v);
  }
  assert(used.size===m*f,"not all boundary slots covered");
 }
 const used=new Uint8Array(N*N);
 function mark(x,y){
  const a=Math.min(x,y),b=Math.max(x,y);
  assert(a!==b&&!used[a*N+b],"duplicate remote route, triangle or square");
  used[a*N+b]=1;
 }
 const supports=B.map(()=>[]);
 words.forEach((w,x)=>w.forEach((p,i)=>supports[i*m+p].push(x)));
 for(const P of supports)for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)mark(P[i],P[j]);
 edges.forEach(([x,y])=>mark(x,y));
 for(const P of lists)for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)mark(P[i],P[j]);
 assert(used.reduce((a,b)=>a+b,0)===N*(N-1)/2,"unfilled remote pair");
 return {remoteVertices:N,remoteEdges:edges.length,remoteDegree:lists[0].length};
}
function positiveControl(){
 // Hoffman–Singleton: five side-0 pentagons (steps ±1), five side-1
 // pentagons (steps ±2); a cross link has y=x+i*j modulo 5.
 const m=5,f=5;
 const B=Array.from({length:25},(_,i)=>{
  const y=i%5,s=i-y;return [s+(y+2)%5,s+(y+3)%5];
 });
 const words=[],edges=[];
 for(let i=1;i<=4;i++)for(let x=0;x<5;x++){
  const r=words.length;
  words.push(Array.from({length:f},(_,j)=>(x+i*j)%5));
  edges.push([r,5*(i-1)+(x+1)%5]);
 }
 return verifier(B,f,m,words,edges);
}
if(typeof module!=="undefined")module.exports={verifier};
console.log("Hoffman–Singleton positive control:",positiveControl());
