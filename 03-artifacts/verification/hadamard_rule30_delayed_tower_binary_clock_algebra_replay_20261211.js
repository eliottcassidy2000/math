const assert=require('node:assert/strict');
const N=14;let checks=0,max=Array(N+1).fill(1);
const read=(f,t)=>f[t%f.length];
function invert(a){const b=a.slice();for(let m=1;m<b.length;m*=2)for(let i=0;i<b.length;i++)if(i&m)b[i]^=b[i-m];return b;}
function dfs(i,older,old,T,word){
 if(i>N)return;
 const d=Uint8Array.from({length:T},(_,j)=>read(old,j)|read(older,j));
 const coeff=invert(d);
 for(const anchor of [0,1]){
   const f=new Uint8Array(2*T),s=i%(2*T);f[s]=anchor;
   for(let j=1;j<2*T;j++){const x=(s+j)%(2*T),prev=(x+2*T-1)%(2*T);f[x]=f[prev]^d[prev%T];}
   const actual=invert(f);
   for(let k=1;k<2*T;k++)assert.equal(actual[k],coeff[k-1]??0);
   let D=2*T-1;while(D>0&&!actual[D])D--;
   const P=D?2**(1+Math.floor(Math.log2(D))):1, next=Math.max(T,P);
   const w=word+Number(next>T);
   if(w.endsWith('111'))assert(next/8<4,w);
   if(w.endsWith('11011'))assert(next/16<4,w);
   max[i]=Math.max(max[i],next);
   checks++;
   dfs(i+1,old,f.slice(0,P),next,w);
 }
}
dfs(1,Uint8Array.of(0),Uint8Array.of(1),1,'');
console.log(checks+' exact polynomial clock checks; maximal common periods '+max.join(','));
