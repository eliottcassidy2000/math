"use strict";
const assert=require("node:assert/strict");
const mod=(n,m)=>(n%m+m)%m;
function graph(n,f){return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>a!==b&&!!f(a,b)));}
const G=graph(50,(a,b)=>{
 if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5),j=Math.floor(b%25/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return mod(y-x-i*j,5)===0;
 return i===j&&[a<25?1:2,a<25?4:3].includes(mod(y-x,5));
});
function cliques(A,s){
 const n=A.length, out=[];
 function step(P,L){
   if(!s||P.length===s){out.push(P);return;}
   for(let i=0;i<=L.length-(s-P.length);i++){
     const x=L[i];step([...P,x],L.slice(i+1).filter(y=>A[x][y]));
   }
 }
 step([],Array.from({length:n},(_,i)=>i));return out;
}
const heads=G[0].flatMap((x,i)=>x?[i]:[]);
const branches=heads.map(h=>G[h].flatMap((x,i)=>x&&i!==0?[i]:[]));
for(let s of [2,3]){
 const k=7-s,L=branches.slice(0,k).flat(),R=branches.slice(k).flat();
 const X=L.map(a=>L.map(b=>+G[a][b]));
 const C=R.map(a=>L.map(b=>+G[a][b]));
 const Q=X.map((row,i)=>row.map((x,j)=>6*Number(i===j)+Number(Math.floor(i/6)!==Math.floor(j/6))-x-X[i].reduce((a,t,l)=>a+t*X[l][j],0)));
 for(let i=0;i<L.length;i++)for(let j=0;j<L.length;j++)assert.equal(Q[i][j],C.reduce((a,r)=>a+r[i]*r[j],0));
 const A=Q.map((r,i)=>r.map((x,j)=>i!==j&&x===1));
 const all=cliques(A,k);
 const stars=all.filter(P=>s===2||A.some((r,i)=>!P.includes(i)&&P.reduce((a,p)=>a+Number(r[p]),0)===1));
 const keys=P=>P.join(",");
 assert.deepEqual(stars.map(keys).sort(),C.map(r=>keys(r.flatMap((x,i)=>x?[i]:[]))).sort());
 const D=graph(stars.length,(i,j)=>stars[i].every(x=>!stars[j].includes(x)));
 const disjoint=cliques(D,6);
 console.log({erased:s,gramCliques:all.length,starCliques:stars.length,disjointCliques:disjoint.length});
 if(s===3){
  const parts=[];
  function partition(P,chosen){
   if(chosen.size===R.length){parts.push(P);return;}
   const x=R.findIndex((_,i)=>!chosen.has(i));
   for(const Q0 of disjoint)if(Q0.includes(x)&&Q0.every(y=>!chosen.has(y)))partition([...P,Q0],new Set([...chosen,...Q0]));
  }
  partition([],new Set());
  const cases=[];
  for(const P0 of parts){
   const l=P0.flat();
   const opts=[];
   for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
    const o=[];
    function go(q,used,M){
     if(q===6){o.push(M);return;}
     for(const x of P0[j])if(!used.has(x)&&D[P0[i][q]][x])go(q+1,new Set([...used,x]),[...M,[P0[i][q],x]]);
    }
    go(0,new Set(),[]);opts.push(o);
   }
   let pass=0;
   for(const a of opts[0])for(const b of opts[1])for(const c of opts[2]){
     const V=l.map(x=>[]);
     for(const [u,v] of [...a,...b,...c]){V[u].push(v);V[v].push(u);}
     const E=Array.from({length:L.length+R.length},(_,u)=>{
      if(u<L.length)return [...X[u].flatMap((x,v)=>x?[v]:[]),...l.flatMap(v=>stars[v].includes(u)?[L.length+v]:[])];
      const v=u-L.length;return [...stars[v],...V[v].map(w=>L.length+w)];
     });
     const B0=u=>u<L.length?Math.floor(u/6):k+P0.findIndex(Q=>Q.includes(u-L.length));
     if(E.every((row,i)=>E.every((r,j)=>row.filter(x=>r.includes(x)).length+Number(row.includes(j))===6*Number(i===j)+Number(B0(i)!==B0(j)))))pass++;
   }
   cases.push({trials:opts.reduce((z,x)=>z*x.length,1),pass});
  }
  assert.equal(parts.length,2);
  assert.deepEqual(cases.map(c=>c.trials),[512,512]);
  assert.deepEqual(cases.map(c=>c.pass).sort(),[0,1]);
  console.log({candidatePartitions:parts.length,cases});
 }

}
const rows=[];
for(let a=0;a<7;a++)for(let b=0;b<7;b++)
 rows.push([...Array.from({length:7},(_,x)=>mod(a*x+b,7)),a]);
for(let i=0;i<49;i++)for(let j=i+1;j<49;j++)assert.equal(rows[i].filter((x,k)=>x===rows[j][k]).length,1);
for(let k=0;k<8;k++)for(let x=0;x<7;x++)assert.equal(rows.filter(r=>r[k]===x).length,7);
assert.equal(8*(7-1),48);
assert.equal(57*8/15,152/5);
