'use strict';

const assert=(x,msg)=>{if(!x)throw Error(msg)};
const mod=x=>(x+25)%5;
const rot=p=>p.join(",");
function graph(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&f(i,j)))}
const pent=graph(5,(i,j)=>[1,4].includes(mod(i-j)));
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const pet=graph(10,(i,j)=>!pairs[i].some(k=>pairs[j].includes(k)));
const hs=graph(50,(u,v)=>{
 let a=u>=25,b=v>=25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),x=u%5,y=v%5;
 if(a===b)return i===j&&(a?[2,3]:[1,4]).includes(mod(x-y));
 if(a)[i,j,x,y]=[j,i,y,x];
 return mod(y-x-i*j)===0;
});
function group(q,P){
 const id=Array.from({length:q},(_,i)=>i), out=[id], seen=new Set([rot(id)]), gens=[...new Map(P.flat().map(p=>[rot(p),p])).values()];
 for(let i=0;i<out.length;i++)for(const p of gens){const u=out[i].map(p0=>p[p0]),k=rot(u);if(!seen.has(k)){seen.add(k);out.push(u);}}
 const even=out.filter(p=>p.reduce((s,v,i)=>s+p.slice(i+1).filter(x=>x<v).length,0)%2===0).length;
 return {group:out.length,even,generators:gens.length};
}
function audit(A){
 const n=A.length, N=A.map(row=>row.reduce((L,b,j)=>b?[...L,j]:L,[])), d=N[0].length,q=d-1,I=Array.from({length:q},(_,i)=>i);
 assert(n===d*d+1&&N.every(row=>row.length===d),"degrees");
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++) assert(N[x].filter(v=>A[y][v]).length===+!A[x][y],"common neighbor");
 const types={};
 for(let x=0;x<n;x++)for(const y of N[x])if(x<y){
  const R=N[x].filter(v=>v!==y),C=N[y].filter(v=>v!==x);
  const S=R.map(r=>C.map(c=>N[r].filter(v=>A[c][v])[0]));
  assert(new Set(S.flat()).size===q*q,"grid");
  const P=I.map(i=>I.map(k=>I.map(j=>I.find(l=>S[k][l]===S[i][j]||A[S[i][j]][S[k][l]]))));
  for(const i of I)for(const j of I){
   assert(new Set(I.map(k=>P[i][k][j])).size===q,"latin rows");
   for(const k of I) assert(P[k][i][P[i][k][j]]===j,"inverse");
   for(const k of I)if(i!==k){
    const m=I.filter(h=>h!==k).map(h=>P[h][k][P[i][h][j]]);
    assert(m.length===q-1&&!m.includes(j)&&new Set(m).size===q-1,"two-step");
   }
  }
  const label=JSON.stringify(group(q,P));types[label]=(types[label]??0)+1;
 }
 return {n,d,types}
}

const expected=[[5,2,1,1,5],[10,3,2,2,15],[50,7,720,16,175]];
[pent,pet,hs].forEach((A,i)=>{
 const out=audit(A), [n,d,size,distinct,edges]=expected[i], keys=Object.keys(out.types);
 assert(out.n===n&&out.d===d&&keys.length===1,"type");
 const t=JSON.parse(keys[0]);
 assert(t.group===size&&t.generators===distinct&&out.types[keys[0]]===edges,"transport census");
 console.log(out);
});
for(const [q,num,den] of [[2,3,3],[6,16,5],[56,441,15]]){
 const divisors=Array.from({length:q},(_,j)=>j+1).filter(m=>q%m===0);
 const admitted=divisors.filter(m=>num*(m-1)%den===0);
 assert(String(admitted)===String([1,q]),"quotient arithmetic");
 console.log({q,admitted});
}

