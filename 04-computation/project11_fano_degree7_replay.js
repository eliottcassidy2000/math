// node project11_fano_degree7_replay.js
const assert=require('node:assert/strict');
function mul(a,b){let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&128)a^=131;}return c;}
const rows=Array.from({length:128},(_,a)=>Array.from({length:7},()=>{let b=a;a=mul(a,a);return b;}));
const labels=Array.from({length:7},(_,i)=>i);
const triples=labels.flatMap(i=>labels.flatMap(j=>labels.filter(k=>i<j&&j<k).map(k=>[i,j,k])));
const ap=S=>S.some(x=>S.some(y=>x!==y&&S.includes((2*x-y+7)%7)));
const spaces=new Set(),fail=new Set();
for(let a=1;a<128;a++)for(let b=a+1;b<128;b++)for(let c=b+1;c<128;c++){
 if(c===(a^b))continue;
 let sig=[a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y).join(',');
 if(spaces.has(sig))continue;
 spaces.add(sig);
 for(let [i,j,k] of triples){
   const ix=rows[a],jx=rows[b],kx=rows[c];
   const d=(u,v,w)=>mul(ix[u],mul(jx[v],kx[w]));
   if((d(i,j,k)^d(i,k,j)^d(j,i,k)^d(j,k,i)^d(k,i,j)^d(k,j,i))===0)fail.add([i,j,k].join(','));
 }
}
assert.equal(spaces.size,11811);
for(const T of triples)assert.equal(fail.has(T.join(',')),!ap(T));
const answer=[];
for(let r of [3,4]){
 const robust=[];
 for(let f=0;f<=4;f++){
  let best=null;
  for(let S=0;S<128;S++){
    let B=labels.filter(i=>S>>i&1);if(B.length<r+f)continue;
    let pass=true;
    for(let X=S;;X=(X-1)&S){
       let A=labels.filter(i=>X>>i&1);
       if(A.length===B.length-f){
        let T=r===3? A:labels.filter(i=>!(X>>i&1));
        if(T.length===3&&fail.has(T.join(',')))pass=false;
       }
       if(!X)break;
    }
    if(pass)best=Math.min(best??Infinity,B.length);
  }
  robust.push(best);
 }
 answer.push(robust);
}
assert.deepEqual(answer,[[3,5,6,7,null],[4,6,7,null,null]]);
console.log({subspaces:spaces.size,minors:spaces.size*35,badTriples:fail.size,answer});