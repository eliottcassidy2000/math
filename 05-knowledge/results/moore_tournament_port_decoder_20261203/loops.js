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
  const Q=I.map(i=>I.map(j=>I.map(a=>P[0][j].indexOf(P[i][j][P[0][i][a]]))));
const label=JSON.stringify({P:group(q,P),Q:group(q,Q)});types[label]=(types[label]??0)+1;
 }
 return {n,d,types}
}

for(const [i,A] of [pent,pet,hs].entries()){
 const ans=audit(A),ks=Object.keys(ans.types),t=JSON.parse(ks[0]);
 assert(ks.length===1&&t.Q.group===[1,1,120][i],"loop group");
 console.log(ans);
}
function match(S){
 if(!S.length)return [[]];
 let [a,...R]=S;
 return R.flatMap(b=>match(R.filter(c=>c!==b)).map(t=>[6*a+b,...t]));
}
const I=Array.from({length:6},(_,i)=>i), pairs15=match(I);
const key=A=>[...A].sort((a,b)=>a-b).join(",");
const mindex=new Map(pairs15.map((a,i)=>[key(a),i])), edge=(a,b)=>Math.min(a,b)*6+Math.max(a,b);
function covers(start,used,D){
 if(D.length===5){all.push(D);return;}
 for(let k=start;k<15;k++)if(pairs15[k].every(e=>!used.has(e)))covers(k+1,new Set([...used,...pairs15[k]]),[...D,k]);
}
const all=[];covers(0,new Set(),[]);
assert(pairs15.length===15&&all.length===6,"pentads");
const index=new Map(all.map((x,i)=>[key(x),i]));
const P=I.map(i=>I.map(j=>I.map(a=>{
 const swap=x=>x===i?j:x===j?i:x;
 return index.get(key(all[a].map(k=>mindex.get(key(pairs15[k].map(e=>edge(swap(Math.floor(e/6)),swap(e%6))))))));
})));
for(const i of I)for(const a of I){
 assert(new Set(I.map(j=>P[i][j][a])).size===6,"pentad direct");
 for(const j of I)if(i!==j){
  assert(P[j][i][P[i][j][a]]===a&&P[i][j][a]!==a,"pentad inverse");
  const b=I.filter(k=>k!==j).map(k=>P[k][j][P[i][k][a]]);
  assert(new Set(b).size===5&&!b.includes(a),"pentad second");
 }
}
console.log({pentads:all.length,group:group(6,P)});

