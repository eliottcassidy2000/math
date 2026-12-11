const assert=require('node:assert/strict');
function bank(c){
 const edges=[];
 if(c===9){for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(i!==0||j!==1)edges.push([i,j]);}
 else{
   const n=Math.floor(c/2);
   for(let i=0;i<n;i++)for(const d of [1,2])edges.push([i,(i+d)%n]);
   if(c%2){const [u,v]=edges[0];edges[0]=[u,n];edges.push([n,v]);}
 }
 return Array.from({length:1+Math.max(...edges.flat())},(_,i)=>edges.flatMap((e,j)=>e.includes(i)?[j]:[]));
}
function read(bits,S){
 let v=0;
 for(let j=1;j<S.length;j++)v|=(((bits>>S[0])^(bits>>S[j]))&1)<<(j-1);
 return v;
}
let cases=0,ambig=0;
for(let c=9;c<=13;c++){
 const B=bank(c), map=new Map(), groups=[];
 assert.equal(B.length,Math.ceil(c/2));
 for(let x=0;x<c;x++)for(let y=x+1;y<c;y++)for(let z=y+1;z<c;z++)for(let w=z+1;w<c;w++)groups.push([x,y,z,w]);
 const add=(u,A)=>{const key=u.join('');if(!map.has(key))map.set(key,new Set());map.get(key).add(A);cases++;};
 for(let A=0;A<1<<c;A+=2){
   const w=B.map(S=>read(A,S));add(w,A);
   for(let i=0;i<B.length;i++)for(let v=0;v<1<<(B[i].length-1);v++)if(v!==w[i]){
     const u=w.slice();u[i]=v;add(u,A);
   }
 }
 for(const states of map.values())if(states.size>1){
   assert(states.size<=4);
   assert(groups.some(S=>new Set([...states].map(A=>read(A,S))).size===states.size));ambig++;
 }
}
console.log(cases+' one-lie transcript insertions and '+ambig+' ambiguous transcripts resolved by a last quadruple.');