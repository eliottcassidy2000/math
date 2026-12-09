
function model(n){
const arcs=[];for(let a=0;a<n;a++)for(let b=a+2;b<n;b++)arcs.push([a,b]);const d=arcs.length,M=(1<<d)-1;
const perm=arcs.map(([a,b])=>arcs.findIndex(([c,e])=>c===n-1-b&&e===n-1-a));
function R(j){return perm.reduce((r,p,i)=>r|(((j>>i)&1)<<p),0)}
const q=Array.from({length:M+1},(_,j)=>Math.min(j,M^j,R(j),M^R(j)));
return {arcs,d,M,perm,q,R}}
function inspect(n){
const {d,M,perm,q,R,arcs}=model(n),N=M+1;
const count=ds=>new Set(q.map((_,j)=>ds.map(x=>q[(j+x)&M]).join())).size;
let two=[],dist={};for(let k=1;k<N;k++){const c=count([0,k]);if(c===N)two.push(k);dist[c]=(dist[c]||0)+1;}
let firstContiguous=1;while(count(Array.from({length:firstContiguous},(_,i)=>i))<N)firstContiguous++;
let three=[];if(!two.length)for(let a=1;a<N;a++)for(let b=a+1;b<N;b++)if(count([0,a,b])===N)three.push([a,b]);
let fibers={};for(let i=0;i<N;i++)(fibers[q[i]]??=[]).push(i);
let adaptive={},worst=0;
for(const [label,A] of Object.entries(fibers)){
 let choices=[];for(let k=1;k<N;k++)if(new Set(A.map(j=>q[(j+k)&M])).size===A.length)choices.push(k);
 adaptive[label]=choices;worst=Math.max(worst,choices.length?2:3);
}
return {n,arcs,perm,N,firstContiguous,two,dist,three:three.length,firstThree:three.slice(0,6),worst,hard:Object.entries(adaptive).filter(([,v])=>v.length===0).map(([i])=>fibers[i]),fibers};
}

const {arcs,M,q}=model(5),P=[];
function ps(a=[]){if(a.length===5){P.push(a);return}for(let j=0;j<5;j++)if(!a.includes(j))ps([...a,j]);}ps();
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const canon=Array.from({length:64},(_,x)=>{
 function a(i,j){if(i>j)return 1-a(j,i);const k=arcs.findIndex(([u,v])=>u===i&&v===j);return k<0?1:(x>>k)&1}
 let v=1024;
 for(const p of P){let y=pairs.reduce((u,[i,j],k)=>u|(a(p[i],p[j])<<k),0);v=Math.min(v,y,1023-y)}
 return v;
});
function test(q,n=2){
 let best=0,good=[],counts={};
 function f(ds,start){if(ds.length===n){
  const c=new Set(q.map((_,j)=>ds.map(x=>q[(j+x)&63]).join())).size;
  if(c>best){best=c;good=[]}if(c===best)good.push(ds.slice());counts[c]=(counts[c]||0)+1;return;}
  for(let k=start;k<64;k++) f([...ds,k],k+1);
 } f([0],1);
 return {best,good:good.slice(0,20),total:good.length,counts};
}
let y=4;const bq=canon.map(()=>{let z=q[y];y=(9*y-21)&63;return z;});y=4;const bn=canon.map(()=>{let z=canon[y];y=(9*y-21)&63;return z;});

const out=[];
for(const [name,report,n] of [["ordinal",q,canon],["aliquot",bq,bn]]){
 const fs={}; n.forEach((v,j)=>(fs[v]??=[]).push(j));
 function split(A){
  if(A.length===1)return A[0];
  const want=A.length>>1;
  for(let k=0;k<64;k++){
   const maps={};A.forEach(j=>(maps[report[(j+k)&63]]??=[]).push(j));
   const ways=new Map([[0,[]]]);
   for(const [z,B] of Object.entries(maps))for(const [w,sz] of Array.from(ways).reverse())if(w+B.length<=want&&!ways.has(w+B.length))ways.set(w+B.length,[...sz,+z]);
   if(ways.has(want)){
    const yes=ways.get(want), L=A.filter(j=>yes.includes(report[(j+k)&63])), R=A.filter(j=>!L.includes(j));
    const l=split(L),r=split(R); if(l!==null&&r!==null)return {offset:k,yes,left:l,right:r};
   }
  }return null;
 }
 const cost=(x,l=0)=>typeof x==="number"?l:cost(x.left,l+1)+cost(x.right,l+1);
 const depth=x=>typeof x==="number"?0:1+Math.max(depth(x.left),depth(x.right));
 out.push([name,Object.entries(fs).map(([id,A])=>{const tree=split(A);return {id:+id,size:A.length,tree,cost:tree===null?null:cost(tree),depth:tree===null?null:depth(tree)};})]);
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const require=(b,m)=>{if(!b)throw Error(m)};
// Independent decoding checks of the balanced-tree certificates.
for(const [name,rows] of out){
 const e=name==="ordinal"?q:bq, n=name==="ordinal"?canon:bn;
 function decode(tree,j){let x=tree;while(typeof x!=="number")x=x.yes.includes(e[(j+x.offset)&63])?x.left:x.right;return x;}
 for(let j=0;j<64;j++)require(decode(rows.find(x=>x.id===n[j]).tree,j)===j,"bit tree decoding");
 require(rows.reduce((a,b)=>a+b.cost,0)===199,"conditional code optimum");
 require(rows.every(x=>x.depth===Math.ceil(Math.log2(x.size))),"per-fibre depth");
 const one={}; n.forEach((z,j)=>(one[z]??=[]).push(j));
 let probes=0;
 for(const [id,A] of Object.entries(one)){
  if(A.length===1)continue;
  const score=Array.from({length:64},(_,k)=>{
   const buckets={};for(const j of A)(buckets[e[(j+k)&63]]??=[]).push(j);
   return [k,...Object.values(buckets).filter(x=>x.length>1)];
  }).sort((a,b)=>a.slice(1).flat().length-b.slice(1).flat().length)[0];
  probes+=A.length;
  if(score.length>1){
   const [offset,X]=score;
   require(+id===41&&score.length===2&&X.length===2,"single ambiguous pair");
   require(eq([offset,X],name==="ordinal"?[2,[14,45]]:[12,[38,40]]),"selective collision");
   const repair=name==="ordinal"?0:1;
   require(e[(X[0]+repair)&63]!==e[(X[1]+repair)&63],"single-bit repair");
   probes+=2;
  }
 }
 require(probes===64,"optional full edge probe accounting");
 console.log(name,JSON.stringify(rows),{totalFollowupBits:199,fullReads:probes});
}
// Quotient identity in the two-dimensional real standard trace of C3.
const chi=a=>a%3===0?2:-1;
for(let a=0;a<3;a++)for(let b=0;b<3;b++)require(chi(a)*chi(b)===chi(a+b)+chi(a-b),"paired line return");
