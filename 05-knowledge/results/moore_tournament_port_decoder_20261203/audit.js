'use strict';

const assert=(x,msg)=>{if(!x)throw Error(msg)};
const mod=(x,p=5)=>((x%p)+p)%p;
const base=(i,j)=>[1,2].includes(mod(j-i));
function carrier(k){
const m=k===1?5:25, n=2*m;
const A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>{
 if(u===v)return false;
 const s=Math.floor(u/m),t=Math.floor(v/m),a=u%m,b=v%m,x=a%5,y=b%5,i=Math.floor(a/5),j=Math.floor(b/5);
 if(s===t)return i===j?base(x,y):base(i,j);
 if(s===0)return k===1?x===y:mod(y-x-i*j)===0;
 return k===1?x!==y:mod(x-y-i*j)!==0;
}));
const score=A.map(row=>row.filter(Boolean).length);
const sheets=[score.map((s,i)=>s<=(k===1?3:17)?i:-1).filter(i=>i>=0),score.map((s,i)=>s>(k===1?3:17)?i:-1).filter(i=>i>=0)];
const tr=(u,v,S)=>S.filter(w=>A[v][w]&&A[w][u]).length;
const G=Array.from({length:n},()=>Array(n).fill(false));
for(let s=0;s<2;s++)for(const u of sheets[s])for(const v of sheets[s])if(A[u][v]&&tr(u,v,sheets[s])===s+1)G[u][v]=G[v][u]=true;
for(const u of sheets[0])for(const v of sheets[1])if(A[u][v])G[u][v]=G[v][u]=true;
const d=k===1?3:7;
for(let u=0;u<n;u++){
 assert(G[u].filter(Boolean).length===d,"degree");
 for(let v=u+1;v<n;v++)assert(G[u].filter((b,w)=>b&&G[v][w]).length===+!G[u][v],"CN");
}
let H=null;if(n<=10){
const dp=Array.from({length:1<<n},()=>Array(n).fill(0));for(let v=0;v<n;v++)dp[1<<v][v]=1;
for(let mask=1;mask<(1<<n);mask++)for(let u=0;u<n;u++)if(dp[mask][u])for(let v=0;v<n;v++)if(!(mask&(1<<v))&&A[u][v])dp[mask|(1<<v)][v]+=dp[mask][u];
H=dp.at(-1).reduce((a,b)=>a+b,0)
}
return {n,d,scores:[...new Set(score)],H};
}
for(const k of [1,2])console.log(carrier(k));
const q=56,p=59,Q=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
let min=Infinity,max=0;
for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){let c=0;for(let k=0;k<q;k++)if(k!==i&&k!==j&&Q.has(mod(k-i,p))!==Q.has(mod(k-j,p)))c++;min=Math.min(min,c);max=Math.max(max,c);}
assert(min===26&&max===29,"row code");console.log({q,min,max,within:3*q-4,across:min*(q-2)});

{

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


const q=6, I=Array.from({length:q},(_,i)=>i), x=0,y=1;
const A=hs,N=A.map(row=>row.reduce((L,b,j)=>b?[...L,j]:L,[]));
const R=N[x].filter(v=>v!==y),C=N[y].filter(v=>v!==x);
const S=R.map(r=>C.map(c=>N[r].find(v=>A[c][v])));
function transTable(T){return I.map(i=>I.map(k=>I.map(j=>I.find(l=>T[k][l]===T[i][j]||A[T[i][j]][T[k][l]]))));}
const P=transTable(S);
function perms(xs){if(!xs.length)return [[]];return xs.flatMap(a=>perms(xs.filter(b=>a!==b)).map(t=>[a,...t]));}
const perms6=perms(I);
let hist={};
for(const flip of [false,true]){
 const T=flip?transTable(I.map(i=>I.map(j=>S[j][i]))):P;
 for(const r of perms6)for(const c of perms6){
  let b=0;
  for(let i=0;i<q;i++){
   out:for(let j=0;j<q;j++)for(let a=0;a<q;a++)if(T[r[i]][r[j]][c[a]]!==c[P[i][j][a]]){b++;break out;}
  }
  hist[b]=(hist[b]??0)+1;
 }
}
assert(hist[0]===1440&&hist[6]===1035360&&Object.keys(hist).length===2,'readdressing census');console.log({hist}); 

}