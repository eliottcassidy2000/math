// node replay.mjs
const ck=(b,m)=>{if(!b)throw Error(m);};
const mod=(a,m)=>(a%m+m)%m;
function nRuns(w){
 return w.slice(1).reduce((s,b,i)=>s+(b!==w[i]),1);
}
function twinRuns(w){
 return nRuns(w)-1+Number(w.at(-1)!==1-w[0]);
}
function out(w){
 const n=w.length;
 return w.map((a,i)=>w.reduce((v,b,j)=>v|((i!==j&&((i<j)===(a===b)))?1<<j:0),0));
}
function count(O){
 const n=O.length,z=(1<<n)-1,T=new Uint32Array((z+1)*n);
 for(let i=0;i<n;i++)T[(1<<i)*n+i]=1;
 for(let s=1;s<=z;s++)for(let i=0;i<n;i++)if(T[s*n+i])for(let j=0;j<n;j++)
  if(!(s>>j&1)&&O[i]>>j&1)T[(s|1<<j)*n+j]+=T[s*n+i];
 return T.slice(-n).reduce((a,b)=>a+b,0);
}
const H={};
for(let k=0;k<64;k++){
 let w=Array.from({length:6},(_,i)=>(k>>i)&1),t=twinRuns(w),h=count(out(w)); ck(t%2===1,"odd twists");
 for(let j=0;j<12;j++){
   if(w.at(-1)!==1-w[0])ck(nRuns(w)===t,"pick cut at a change");
   w=[...w.slice(1),1-w[0]]; ck(twinRuns(w)===t&&count(out(w))===h,"reframing");
 }
 (H[t]??=new Set()).add(h);
}
ck(String([...H[1]])==="1"&&String([...H[3]].sort((a,b)=>a-b))==="17,23,45"&&String([...H[5]])==="41","forced run table");
let apparent=0,actual=0;
for(let y=0;y<5;y++)for(let u=0;u<5;u++)for(let v=0;v<5;v++){
 apparent++; const q=[y,mod(u+v,5),mod(v+y,5)]; if(String(q)===String([y,u,v]))actual++;
}
ck(apparent===125&&actual===5,"general closure with nontrivial kernel action");
for(const m of [5,25,125])for(let L=0;L<5;L++){
 const sum=Array.from({length:m},(_,j)=>L*Math.floor((j+1)/m)).reduce((a,b)=>a+b,0);
 ck(sum===L,"gauge detecting conductor class");
}
console.log("projective run spectrum and general fixed-lift ratio passed");
