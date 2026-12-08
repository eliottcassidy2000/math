'use strict';
const assert=require('node:assert/strict');
function atlas(q,k,poly){
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a>>k)a^=poly;}return r;}
 const N=q*q+q+1,p=[1];for(let i=1;i<(1<<k)-1;i++) p.push(mul(p.at(-1),2));
 if(new Set(p).size!==p.length)throw Error('not primitive');
 const lab=new Map(p.map((x,i)=>[x,i%N]));
 const S=[0,...p.filter((_,i)=>i%N===0)];
 const pencils=new Map();const dir=new Map();
 for(let i=1;i<N;i++){let L=S.map(x=>lab.get(p[i]^x)).sort((a,b)=>a-b),key=L.join(',');
 if(!pencils.has(key))pencils.set(key,pencils.size);dir.set(i,pencils.get(key));}
 const E=Array.from({length:N-1},(_,j)=>[dir.get(j+1),dir.get(N-j-1)]);
 return {N,pencils:[...pencils.keys()],E};
}
function transitions(n){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const incidence=Array.from({length:n},(_,i)=>edges.map((e,j)=>e.includes(i)?j:-1).filter(x=>x>=0));
 const types={};for(let k=0;k<(n===3?1:3**n);k++){
 let par=Array.from({length:edges.length},(_,i)=>i),root=i=>par[i]===i?i:root(par[i]);let z=k;
 for(const list of incidence){
  if(n===3){par[root(list[0])]=root(list[1]);continue;}
  const m=1+z%3;z=Math.floor(z/3);const [a,b]=list.filter((_,i)=>i!==0&&i!==m);
  par[root(list[0])]=root(list[m]);par[root(a)]=root(b);
 }
 const C=new Map();for(let i=0;i<edges.length;i++){const j=root(i);C.set(j,(C.get(j)||0)+1);}
 const key=[...C.values()].sort((a,b)=>a-b).join('+');types[key]=(types[key]||0)+1;
 }return types;
}
function hp(n,edge){const N=1<<n,A=Array.from({length:n},()=>Array(n).fill(false)),D=Array.from({length:N},()=>Array(n).fill(0));for(let i=0;i<n;i++){D[1<<i][i]=1;for(let j=0;j<n;j++)A[i][j]=i!==j&&edge(i,j);}for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j][j]+=D[s][i];return D[N-1].reduce((a,b)=>a+b,0);}
function little(){const {E}=atlas(2,3,11);let pairs={};for(let m=0;m<8;m++){let D=new Set(),W=new Set();for(let i=1;i<=3;i++){let s=m>>(i-1)&1?i:7-i;D.add(s);W.add(E[s-1].join());}
const h=hp(3,(i,j)=>W.has([i,j].join())),g=hp(7,(i,j)=>D.has((j-i+7)%7));
pairs[h+','+g]=(pairs[h+','+g]||0)+1;}return pairs;}
for(const [q,k,P] of [[2,3,11],[4,6,67]]){
 const {N,pencils,E}=atlas(q,k,P);assert.equal(pencils.length,q+1);
 assert.equal(new Set(E.map(e=>e.join())).size,N-1);
 const perm=Array(q+1).fill(null);for(let i=1;i<N;i++){const from=E[i-1][0],to=E[(q*i)%N-1][0];if(perm[from]!==null)assert.equal(perm[from],to);perm[from]=to;}
 assert.equal(perm.filter((a,i)=>a===i).length,q===2?0:2);
 let fixed=0;
 for(let mask=0;mask<1<<((N-1)/2);mask++){
  const D=new Set();for(let j=1;j<=(N-1)/2;j++)D.add((mask>>(j-1)&1)?j:N-j);
  if([...D].every(x=>D.has(q*x%N)))fixed++;}
 assert.equal(fixed,q===2?2:16);
}
assert.deepEqual(little(),{'1,175':6,'3,189':2});
assert.deepEqual(transitions(3),{'3':1});
assert.deepEqual(transitions(5),{'10':132,'3+3+4':15,'3+7':60,'4+6':30,'5+5':6});
console.log('Ordered-line atlas, exact orientation cubes, Frobenius, and mirror-transition counts verified.');
