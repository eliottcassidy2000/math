'use strict';
const assert=require('node:assert/strict');
const d=57,q=56,k=28,n=d*d+1;
const leaf=(i,x)=>1+d+i*q+x;
let seed=0xe17ab97b;
function rand(m){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%m;}
function perm(){const v=Array.from({length:k},(_,i)=>i);
 for(let i=k-1;i>0;i--){const j=rand(i+1);[v[i],v[j]]=[v[j],v[i]];}return v;}
const Q=Array.from({length:d},()=>Array(d));
const C5=process.argv.includes('--pentagon');
const M=[5,6,5,6,6];
const groups=[];let at=0;
for(let a=0;a<5;a++)groups.push(Array.from({length:M[(a+4)%5]+M[a]},()=>at++));
assert(at===q);
function shuffle(a){a=a.slice();for(let i=a.length-1;i>0;i--){const j=rand(i+1);[a[i],a[j]]=[a[j],a[i]];}return a;}
for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){
 let f;
 if(!C5)f=perm().map(x=>k+x).concat(perm());
 else{
  f=Array(q);
  const L=groups.map(shuffle),R=groups.map(shuffle);
  for(let a=0;a<5;a++)for(let z=0;z<M[a];z++){
   const b=(a+1)%5;
   f[L[a].pop()]=R[b].pop();f[L[b].pop()]=R[a].pop();
  }
  assert(L.concat(R).every(x=>x.length===0));
 }
 Q[i][j]=f;Q[j][i]=Array(q);f.forEach((y,x)=>Q[j][i][y]=x);
}
function adj(){
 const N=Array.from({length:n},()=>[]);
 function add(u,v){N[u].push(v);N[v].push(u);}
 for(let i=0;i<d;i++){add(0,i+1);for(let x=0;x<q;x++)add(i+1,leaf(i,x));}
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let x=0;x<q;x++)add(leaf(i,x),leaf(j,Q[i][j][x]));
 assert(N.every(L=>L.length===d));assert(N.reduce((s,L)=>s+L.length,0)===185250);
 return N;
}
const key=(u,v)=>u<v?u*n+v:v*n+u;
function census(N){
 const pair=new Uint8Array(n*n);
 let twice=0,holes=0;
 for(const L of N)for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)twice+=pair[key(L[i],L[j])]++;
 for(let i=0;i<n;i++)for(const j of N[i])assert(pair[key(i,j)]===0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!pair[key(i,j)])++holes;
 return {square:twice/2,holes:holes-92625,codeg:pair};
}
let N=adj(),s=census(N);
console.log('start',s.square,s.holes);
const cost=(N,u,v)=>{
 const t=new Set(N[v]);let w=0;
 for(const a of N[u])for(const b of N[a])if(t.has(b))++w;
 return w;
};
function findAndTrade(i,j,N,s){
 const f=Q[i][j];const mid=N.map(L=>L.slice());
 for(let x=0;x<q;x++){
  const u=leaf(i,x),v=leaf(j,f[x]);
  mid[u]=mid[u].filter(w=>w!==v);mid[v]=mid[v].filter(w=>w!==u);
 }
 const costOld=f.map((y,x)=>cost(mid,leaf(i,x),leaf(j,y)));
 let best;
 for(let x=0;x<q;x++)for(let z=x+1;z<q;z++){
  const y=f[x],w=f[z],u=leaf(i,x),v=leaf(i,z);
  if(s.codeg[key(u,leaf(j,w))]||s.codeg[key(v,leaf(j,y))])continue;
  const delta=cost(mid,u,leaf(j,w))+cost(mid,v,leaf(j,y))-costOld[x]-costOld[z];
  if(delta<0&&(!best||delta<best.delta))best={x,z,y,w,delta};
 }
 if(!best)return null;
 const {x,z,y,w,delta}=best;
 f[x]=w;f[z]=y;Q[j][i][w]=x;Q[j][i][y]=z;
 return {i,j,x,z,y,w,delta};
}
let total=0;
for(let i=0;i<(process.argv.includes('--full')?2:1);i++)for(let j=i+1;j<(process.argv.includes('--full')?d:9);j++){
 const tr=findAndTrade(i,j,N,s);if(!tr)continue;
 const N2=adj(),s2=census(N2);
 assert(s2.square-s.square===tr.delta);
 if(total<8)console.log(JSON.stringify(tr),'squares',s2.square);
 N=N2;s=s2;total++;
}
console.log('end',s.square,s.holes,total);

function hsTrade(){
 const e=Array.from({length:50},()=>new Set);
 const edge=(a,b,on)=>{if(on){e[a].add(b);e[b].add(a);}else{e[a].delete(b);e[b].delete(a);}};
 for(let i=0;i<5;i++)for(let x=0;x<5;x++){
  edge(5*i+x,5*i+(x+1)%5,true);edge(25+5*i+x,25+5*i+(x+2)%5,true);
  for(let j=0;j<5;j++)edge(5*i+x,25+5*j+(x+i*j)%5,true);
 }
 const hubs=[...e[0]],L=hubs.map(h=>[...e[h]].filter(v=>v!==0));
 const sel=(x,part)=>[...e[x]].filter(y=>L[part].includes(y))[0];
 const moves=L[0].map(x=>[x,sel(x,1),sel(x,2),sel(sel(x,2),1),sel(sel(x,1),2)]);
 for(const [x,y,z] of moves){edge(x,y,false);edge(x,z,false);}
 for(const [x,y,z,w,v] of moves){edge(x,w,true);edge(x,v,true);}
 let pairs=0;
 for(let x=0;x<50;x++){
  assert.equal(e[x].size,7);
  for(let y=x+1;y<50;y++){
   const c=[...e[x]].filter(z=>e[y].has(z)).length;
   assert(!e[x].has(y)||c===0);pairs+=c*(c-1)/2;
  }
 }
 assert(pairs/2>=2*(7-3)*moves.length);
 console.log('Hoffman–Singleton, full two-strip detour:',pairs/2,'squares, moved rows',moves.length);
}
hsTrade();
const hcount=A=>{
 const n=A.length;
 for(let i=0;i<n;i++){assert(!(A[i]>>i&1));for(let j=i+1;j<n;j++)assert.equal((A[i]>>j&1)+(A[j]>>i&1),1);}
 const f=(1<<n)-1,D=new Int32Array((f+1)*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<f;s++)for(let i=0;i<n;i++)if(D[s*n+i])for(let b=A[i]&~s;b;b&=b-1){
  let k=b&-b;D[(s|k)*n+31-Math.clz32(k)]+=D[s*n+i];
 }
 return A.reduce((z,_,i)=>z+D[f*n+i],0);
};
assert.equal(hcount([36,73,58,97,107,66,5]),89);
assert.equal(hcount([42,108,113,724,899,472,913,775,527,39]),13963);
