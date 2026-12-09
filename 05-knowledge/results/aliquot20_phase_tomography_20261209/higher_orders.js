'use strict';
const assert=require('node:assert/strict');
function test(n){
 const ar=[],N=1<<((n-1)*(n-2)/2),M=N-1,id=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=ar.length;ar.push([i,j]);}
 const perm=ar.map(([a,b])=>id[n-1-b][n-1-a]);
 const R=x=>perm.reduce((v,j,i)=>v|((x>>i&1)<<j),0);
 const q=Array.from({length:N},(_,x)=>Math.min(x,M^x,R(x),M^R(x)));
 const t=new Int32Array(N).fill(-1);
 const adj=(x,i,j)=>i<j?(j===i+1?1:((x>>id[i][j])&1)):1-adj(x,j,i);
 let nodes=0;
 for(let x=0;x<N;x++)if(t[x]<0){
  const lab=nodes++;
  function walk(p,mask){
   if(p.length===n){let w=0;for(let k=0;k<ar.length;k++){const [i,j]=ar[k];w|=(adj(x,p[i],p[j])<<k);}
    t[w]=t[R(w)]=lab;return;
   }
   for(let i=0;i<n;i++)if(!(mask>>i&1)&&(!p.length||adj(x,p.at(-1),i))){
    p.push(i);walk(p,mask|(1<<i));p.pop();
   }
  }
  walk([],0);
 }
 const jj=new Map(),j=q.map((v,x)=>{const s=v+":"+t[x];if(!jj.has(s))jj.set(s,jj.size);return jj.get(s);});

 return {q,t,j,J:jj.size,N,M};
}

function clock(n){
 const {j,J,N,M}=test(n), H=[];let w=4;
 for(let i=0;i<N;i++){H.push(j[w]);w=(9*w-21)&M;}
 return {j,J,N,M,H};
}
function cycles(H,J,k){
 const N=H.length,M=N-1, A=new Int32Array(2*J),sz=new Int32Array(2*J).fill(1);
 for(let i=0;i<A.length;i++)A[i]=i;
 function root(v){while(v!==A[v]){A[v]=A[A[v]];v=A[v];}return v;}
 let c=0;
 for(let i=0;i<N;i++){
  let u=root(H[i]),v=root(J+H[(i+k)&M]);if(u===v){c++;continue;}
  if(sz[u]>sz[v])[u,v]=[v,u];A[u]=v;sz[v]+=sz[u];
 }
 return c;
}
const a=clock(6),b=clock(7);
assert.equal(a.J,530);assert.equal(b.J,16583);
assert.equal(cycles(a.H,a.J,256),100);
assert.equal(cycles(b.H,b.J,8192),3840);
assert.equal(cycles(a.H,a.J,64),0);
assert.equal(cycles(b.H,b.J,19),0);
const pass=Array.from({length:a.N-1},(_,i)=>i+1).filter(k=>cycles(a.H,a.J,k)===0);
assert.equal(pass.length,34);
const [x,y,z,v]=[724,213,552,41];
assert.equal(a.j[x],a.j[y]);assert.equal(a.j[z],a.j[v]);assert.notEqual(a.j[x],a.j[z]);
const f=x=>a.j[(x+256)&1023];
assert.equal(f(x),f(z));assert.equal(f(y),f(v));assert.notEqual(f(x),f(y));
console.log({order6quarterNullity:100,order7quarterNullity:3840,order6AllSuccessful:pass,order7FirstWitness19:true});
