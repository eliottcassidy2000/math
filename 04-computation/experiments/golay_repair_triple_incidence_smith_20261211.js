// node golay_repair_triple_incidence_smith_20261211.js
'use strict';

const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const nt=220,tt=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++)tt.push((1<<i)|(1<<j)|(1<<k));
const cycles=new Set(["01","12","23","34","04"]),m3=x=>((x%3)+3)%3,hex=new Set();
for(let k=0;k<729;k++){
 let x=k,a=[];for(let j=0;j<6;j++){a.push(x%3);x=Math.floor(x/3);}
 let t=a.pop(),S=a.reduce((z,v)=>z+v,0),z=pairs.map(([i,j])=>a[i]+a[j]+t*(cycles.has(""+i+j)?1:-1));
 z.push(S+t,S-t);let b=0,w=0;for(let i=0;i<12;i++)if(m3(z[i])){w++;b|=1<<i;}if(w===6)hex.add(b);
}
const N=tt.map((u,i)=>tt.map((v,j)=>!(u&v)&&hex.has(u|v)?j:-1).filter(x=>x>=0));
const PP=new Set();for(let i=0;i<nt;i++)for(let j of N[i]){
 let h=[i,j,...N[i].filter(k=>N[j].includes(k))].sort((a,b)=>a-b);
 if(h.length!==4)throw Error(h);PP.add(h.join());
}
const P=[...PP].map(z=>z.split(",").map(Number));
const A=tt.map((u,i)=>P.map(c=>+c.includes(i)));
const inv=(a,p)=>{let y=1;while(a*y%p!==1)y++;return y;};
function rank(A,p){
 A=A.map(r=>r.slice());let k=0,C=A[0].length;
 for(let j=0;j<C;j++){let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
   [A[k],A[i]]=[A[i],A[k]];const t=inv(A[k][j],p);
   for(i=k+1;i<A.length;i++)if(A[i][j]){let z=A[i][j]*t%p;for(let c=j;c<C;c++)A[i][c]=(A[i][c]+p*p-z*A[k][c])%p;}
   k++;
 }
 return k;
}

if(hex.size!==132||P.length!==220||N.some(x=>x.length!==12)||A.some(x=>x.reduce((s,v)=>s+v,0)!==4))throw Error('Golay packet counts');
const rows=A.map(r=>r.map((v,i)=>v?i:-1).filter(i=>i>=0));
function G(x){let y=P.map(q=>q.reduce((s,i)=>s+x[i],0));return rows.map(q=>q.reduce((s,i)=>s+y[i],0));}
const trace=[220,0,0,0,0];
for(let i=0;i<220;i++){
 const e=rows.map((_,j)=>+(j===i));let u=e;
 for(let k=1;k<=4;k++){u=G(u);trace[k]+=u[i];}
 u=e;
 for(let a of [0,1,5,9,16]){const y=G(u);u=y.map((v,i)=>v-a*u[i]);}
 if(u.some(x=>x!==0))throw Error(['Gram annihilator',i]);
}
const lam=[0,1,5,9,16],mult=[11,99,54,55,1];
for(let k=0;k<=4;k++)if(trace[k]!==lam.reduce((s,x,i)=>s+mult[i]*x**k,0))throw Error('multiplicities');
function schur(A,p,e){
 const m=p**e,R=A.length,C=A[0].length;let rank=0;A=A.map(row=>row.map(x=>((x%m)+m)%m));
 for(let k=0;k<Math.min(R,C);k++){
  let i=k,j=-1;
  for(;i<R;i++){j=A[i].findIndex((v,c)=>c>=k&&v%p);if(j>=0)break;}
  if(i===R)break;
  [A[i],A[k]]=[A[k],A[i]];
  for(const row of A)[row[k],row[j]]=[row[j],row[k]];
  let z=1;while((z*A[k][k])%m!==1)z++;
  for(let u=k+1;u<R;u++)if(A[u][k]){
   const alpha=z*A[u][k]%m;
   for(let v=k;v<C;v++)A[u][v]=(A[u][v]+m*m-alpha*A[k][v])%m;
  }
  rank++;
 }
 return [rank,A.slice(rank).map(row=>row.slice(rank).map(x=>x/p))];
}
const [u,Z]=schur(A,3,2),[n3]=schur(Z,3,1);
const ranks=[rank(A,2),u,rank(A,5)];
if(ranks.join()!=="209,175,193"||n3!==34)throw Error(['local factors',ranks,n3]);
console.log({hexads:hex.size,partitions:P.length,trace,spectrum:lam.map((x,i)=>[x,mult[i]]),ranks,exactThreeValuationOne:n3,smith:[[1,175],[3,18],[15,16],[0,11]]});
