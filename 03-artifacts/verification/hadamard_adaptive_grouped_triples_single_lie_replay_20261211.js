const assert=require('node:assert/strict');
function bank(c){
 if(c===3)return [[0,1,2],[0,1,2]];
 if(c===4)return [[0,1,2],[0,1,3],[0,2,3]];
 if(c===5)return [[0,1,2],[0,1,2],[0,3,4],[0,3,4]];
 const k=Math.floor(c/3),s=c%3,n=2*k,edges=[];
 for(let i=0;i<n;i++)edges.push([i,(i+1)%n]);
 for(let i=0;i<k;i++)edges.push([i,i+k]);
 for(let i=0;i<s;i++){const [u,v]=edges[i];edges[i]=[u,n+i];edges.push([n+i,v]);}
 return Array.from({length:n+s},(_,i)=>edges.flatMap((e,j)=>e.includes(i)?[j]:[]));
}
function read(bits,S){
 let v=0;
 for(let j=1;j<S.length;j++)v|=(((bits>>S[0])^(bits>>S[j]))&1)<<(j-1);
 return v;
}
let cases=0,ambig=0;
for(let c=3;c<=12;c++){
 const B=bank(c),map=new Map(),groups=[];
 assert.equal(B.length,Math.ceil(2*c/3));
 for(let x=0;x<c;x++)for(let y=x+1;y<c;y++)for(let z=y+1;z<c;z++)groups.push([x,y,z]);
 const add=(w,A)=>{const key=w.join('');if(!map.has(key))map.set(key,new Set());map.get(key).add(A);cases++;};
 for(let A=0;A<1<<c;A+=2){
   const w=B.map(S=>read(A,S));add(w,A);
   for(let i=0;i<B.length;i++)for(let v=0;v<1<<(B[i].length-1);v++)if(v!==w[i]){
     const u=w.slice();u[i]=v;add(u,A);
   }
 }
 for(const states of map.values())if(states.size>1){
   assert(groups.some(S=>new Set([...states].map(A=>read(A,S))).size===states.size));ambig++;
 }
}
console.log(cases+' transcript insertions and '+ambig+' ambiguous transcripts resolved by one triple.');