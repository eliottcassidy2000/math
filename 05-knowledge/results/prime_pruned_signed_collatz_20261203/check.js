"use strict";
const A=require("node:assert/strict");
const N=1_000_000, P=new Uint8Array(8*N+2).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<P.length;p++)if(P[p])for(let j=p*p;j<P.length;j+=p)P[j]=0;
const table=[0,0,0,0];for(let n=1;n<=N;n++)table[2*P[4*n+1]+P[4*n-1]]++;
A.deepEqual(table,[730324,128174,128033,13469]);
for(const [e,want,deg] of [[1,570338,[134738,724229,141033]],[-1,570206,[134980,723994,141026]]]){
 const nxt=new Int32Array(N+1),seen=new Int32Array(N+1),inD=[0,0,0];let edges=0,cy=0;
 for(let n=1;n<=N;n++){
  const s=n%2?3*n+e:n/2;
  if(s<=N&&!P[4*n+e]){nxt[n]=s;edges++;}
  let d=1-P[8*n+e],j=(n-e)/3;
  if(n%6===(e===1?4:2)){A.equal(P[8*n+e],0);if(!P[4*j+e])d++;}
  inD[d]++;
 }
 for(let n=1;n<=N;n++)if(!seen[n]){let v=n;while(v&&!seen[v]){seen[v]=n;v=nxt[v];}if(v&&seen[v]===n)cy++;}
 A.equal(edges,want);A.equal(cy,0);A.deepEqual(inD,deg);
 console.log({e,edges,cy,components:N-edges+cy,inD});
}
for(const [e,a,cutCount,length] of [[1,1,2,3],[-1,1,2,2],[-1,5,2,5],[-1,17,8,18]]){
 let n=a,j=0,cut=[];
 do{if(P[4*n+e])cut.push(n);j++;n=n%2?3*n+e:n/2;}while(n!==a&&j<=length);
 A.equal(n,a);A.equal(j,length);A.equal(cut.length,cutCount);
 console.log({e,a,cut,length});
}
