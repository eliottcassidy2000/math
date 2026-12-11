'use strict';
const assert=require('node:assert/strict');
function mul(a,b){let w=0;while(b){if(b&1)w^=a;b>>=1;a<<=1;if(a&4)a^=7;}return w;}
for(let d=1;d<=3;d++){
 const m=1<<d,h=m>>1,boards=1<<m;
 const wt=Array.from({length:m},(_,i)=>{let a=1;for(let j=0;j<d;j++)if(i>>j&1)a=mul(a,2);return a;});
 const tr=(B,t)=>{let z=0;for(let i=0;i<m;i++)if(B>>i&1)z|=1<<(i^t);return z;};
 const words=[],inv=new Map();
 for(let B=0;B<boards;B++){
   let key=0;
   for(let t=0;t<h;t++){
    let s=0;for(let i=0;i<m;i++)if(B>>i&1)s^=wt[i^t];
    key|=s<<(2*t);
   }
   words[B]=key;inv.set(key,B);
 }
 assert.equal(inv.size,boards);
 const T=Array.from({length:4},(_,x)=>mul(wt[m-1],mul(x,x)));
 let count=0,rev=0,aff=0;
 for(let a=0;a<256;a++){
  const e=Array.from({length:4},(_,i)=>a>>(2*i)&3);
  const upd=words.map(w=>{let z=0;for(let t=0;t<h;t++)z|=e[w>>(2*t)&3]<<(2*t);return inv.get(z);});
  let ok=true;
  for(let s=0;s<d;s++)for(let B=0;B<boards;B++)if(upd[tr(B,1<<s)]!==tr(upd[B],1<<s))ok=false;
  assert.equal(ok,T.every((x,i)=>T[e[i]]===e[x]));
  if(ok){count++;rev+=+(new Set(upd).size===boards);aff+=+((e[0]^e[1]^e[2]^e[3])===0);}
 }
 assert.equal(count,16);assert.equal(rev,4);assert.equal(aff,8);
}
console.log('all 256 candidate value functions at each of one, two and three lanes');
