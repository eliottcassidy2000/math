#!/usr/bin/env node
const make=()=>{
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7}return r};
const V=[[1,0],[0,1],[1,1],[2,1],[3,1]].flatMap(p=>[1,2,3].map(t=>p.map(x=>mul(t,x))));
const A=Array(15).fill(0),E=[],F=[];
for(let u=0;u<15;u++)for(let v=u+1;v<15;v++)if((u/3|0)===(v/3|0)||(mul(V[u][0],V[v][1])^mul(V[u][1],V[v][0]))===1){A[u]|=1<<v;A[v]|=1<<u;E.push([u,v])}else F.push([u,v]);
const pop=n=>{let i=0;for(;n;n&=n-1)i++;return i};
const flip=(u,v)=>{A[u]^=1<<v;A[v]^=1<<u};
const codeg=(u,v)=>pop(A[u]&A[v]);
const possible=(k)=>{
let trials=0, ans=null;
function evaluate(D){
 const pool=F.filter(([u,v])=> codeg(u,v)<=2);
 function add(i,S){
  if(S.length>=k+1){
   trials++;
   let covered=true;
   for(let u=0;u<15;u++)for(let v=u+1;v<15;v++)if(A[u]>>v&1){const c=codeg(u,v);if(c>2)return false;if(c===0)covered=false}
   if(covered){ans=[D.slice(),S.slice()];return true}
  }
  for(;i<pool.length && i+Math.max(1,k+1-S.length)<=pool.length;i++){
   const [u,v]=pool[i];if(codeg(u,v)>2)continue;
   flip(u,v);S.push(pool[i]);const b=add(i+1,S);S.pop();flip(u,v);if(b)return true;
  }return false
 }
 return add(0,[]);
}
function del(i,D){
 if(D.length===k)return evaluate(D);
 for(;i+k-D.length<=E.length;i++){let [u,v]=E[i];flip(u,v);D.push(E[i]);const b=del(i+1,D);D.pop();flip(u,v);if(b)return true}return false
}
del(0,[]);return {trials,ans};
};
return {possible};
};
const {possible}=make();
const expected=[0,1771,483983,6876];
for(let k=0;k<4;k++){const r=possible(k);if(r.trials!==expected[k]||Boolean(r.ans)!==(k===3))throw Error(JSON.stringify(r));console.log(k,JSON.stringify(r));}
