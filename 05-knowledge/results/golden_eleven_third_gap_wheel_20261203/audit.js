"use strict";

function modPow(a,k,n){let b=1;for(a%=n;k;k>>=1,a=a*a%n)if(k&1)b=b*a%n;return b;}
const moduli=[8,9,25,49,121],gens=[3,2,2,3,2], orders=[2,6,20,42,110];
function logs(p){
 const row=[+([3,7].includes(p%8)),+([5,7].includes(p%8))];
 for(let i=1;i<moduli.length;i++)for(let j=0;j<orders[i];j++)if(modPow(gens[i],j,moduli[i])===p%moduli[i]){row.push(j);break;}
 return row;
}
function rank(A,p){
 A=A.map(a=>a.map(x=>(x%p+p)%p));let r=0;
 if(!A.length)return r;
 for(let j=0;j<A[0].length;j++){
  let t=r;while(t<A.length&&!A[t][j])t++;if(t===A.length)continue;
  [A[t],A[r]]=[A[r],A[t]];let v=1;while(A[r][j]*v%p!==1)v++;
  A[r]=A[r].map(x=>x*v%p);
  for(let k=r+1;k<A.length;k++){const d=A[k][j];A[k]=A[k].map((x,i)=>(x-d*A[r][i]+p*p)%p);}
  r++;
 }return r;
}
const L=[2,3,5,7,11],N=[2,2,6,20,42,110];
function cert(seeds){let R=seeds.map(logs);return L.map(p=>{let cols=N.map((n,j)=>n%p?null:j).filter(j=>j!==null);return [p,rank(R.map(r=>cols.map(j=>r[j])),p),cols.length];});}
function minSeeds(){
 const Q=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];let ans=null;
 function rec(a,i){if(ans)return;if(a.length===6){if(cert(a).every(([,s,t])=>s===t))ans=a;return;}
 for(let j=i;j+6-a.length<=Q.length;j++)rec([...a,Q[j]],j+1);}
 rec([],0);return {ans,logs:ans.map(logs),cert:cert(ans)};
}

const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
const free=n=>pairs(n).filter(([i,j])=>j>=i+2);
function board(n,back,op=false){
 const A=Array(n).fill(0),F=new Set(back.map(x=>x.join(',')));
 for(const [a,b] of pairs(n)){const f=b===a+1||(!op)!==F.has([a,b].join(','));if(f)A[a]|=1<<b;else A[b]|=1<<a;}return A;
}
const revPath=A=>A.map((_,i)=>A.reduce((s,x,j)=>s|(((x>>(A.length-1-i))&1)<<(A.length-1-j)),0));
const converse=A=>A.map((_,i)=>A.reduce((s,x,j)=>s|(((x>>i)&1)<<j),0));
function ordFlip(A,a,b){const B=A.slice();B[a]^=1<<b;B[b]^=1<<a;return B;}
function paths(A){const n=A.length,N=1<<n,F=new Int32Array(n*N);
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let x=1;x<N;x++)for(let a=0;a<n;a++){
  let k=F[x*n+a];if(!k)continue;for(let r=A[a]&~x;r;r&=r-1){const z=r&-r;F[(x|z)*n+31-Math.clz32(z)]+=k;}
 }let h=0;for(let a=0;a<n;a++)h+=F[(N-1)*n+a];return h;}
function ranks(A,S,T){const B=Array(A.length).fill(0);let r=0;
 for(let m=S;m;m&=m-1){const a=31-Math.clz32(m&-m);let x=A[a]&T;while(x){const j=31-Math.clz32(x);if(!B[j]){B[j]=x;r++;break;}x^=B[j];}}
 return r;
}
function entropy(A,S){const T=((1<<A.length)-1)^S;return ranks(A,S,T)+ranks(A,T,S);}
const cutTable=A=>Array.from({length:(1<<(A.length-1))-1},(_,i)=>entropy(A,i+1));
const profile=A=>pairs(A.length).map(([i,j])=>[i,j,paths(ordFlip(A,i,j))]);
function census(){
 const L=[[0,2],[3,5]],R=[[0,2],[4,6]];
 const targets=[
  ["S245",board(10,L)],["S217",board(10,R)],["P245",board(10,L,true)],["P217",board(10,R,true)],
  ["31small",ordFlip([2,4,33,7,15,91,31],2,4)],["217small",ordFlip([2,12,41,81,39,75,151,63],0,2)]];
 return targets.map(([nm,A],i)=>{
  const e=cutTable(A), B=targets[i^1][1], q=e.map((v,j)=>v===entropy(B,j+1)?0:j+1).filter(Boolean);
  const p=profile(A),h={};for(const [, ,k] of p)h[k]=(h[k]||0)+1;
  return {nm,A,height:paths(A),delta:q.length,first:q.slice(0,8),witness:p.filter(([,,k])=>[29,31,33,189,215,217,219,231,245,259].includes(k)),h};
 });
}

function seeds(){
 const targets=[3,5,11,13,17,19,23,29,37,91,119,133,161,203,217,245], held={},full={};
 for(let n=3;n<=7;n++){
  const E=free(n),A=board(n,[]),N=1<<E.length;let seen=new Set();const mask0=N-1;
  for(let k=0;k<N;k++){
   if(k){const [i,j]=E[31-Math.clz32(k&-k)];A[i]^=1<<j;A[j]^=1<<i;}
   const h=paths(A);seen.add(h);
   if(targets.includes(h)&&!held[h])held[h]={n,rows:A.slice(),mask:mask0^(k^(k>>1))};
  }
  full[n]={max:Math.max(...seen),unitSeven:[...seen].filter(x=>x%7===0&&x/7%7!==0&&x%3&&x%5&&x%11).sort((a,b)=>a-b),number:seen.size,units:[...seen].filter(h=>h%3&&h%5&&h%7&&h%11).sort((a,b)=>a-b)};
 }
 return {held,full};
}
const S=minSeeds(), T=seeds();
if(S.ans.join()!=='13,17,19,23,29,37'||!S.cert.every(([,r,n])=>r===n))throw Error('CRT rank');
if(T.full[5].units.join()!=='1,13'||T.full[6].unitSeven.length||T.full[6].max!==45||T.full[7].unitSeven.join()!=='91,133')throw Error('least order');
const seedH=[...S.ans,3,5,11,91];
if(seedH.some(h=>!T.held[h]||paths(T.held[h].rows)!==h)||seedH.reduce((a,h)=>a+T.held[h].n,0)!==54)throw Error('budget');
const M=8*9*5*7*11, seen=new Set([1]),queue=[1];
for(let i=0;i<queue.length;i++)for(let h of seedH){
 const t=queue[i]*h%M;if(!seen.has(t)){seen.add(t);queue.push(t);}
}
if(seen.size!==M/2)throw Error('odd closure');
const Q=[[0,1],[1,1]];
const mul=(A,B)=>A.map((r,i)=>B[0].map((_,j)=>r.reduce((v,x,k)=>v+x*B[k][j],0)));
const I=[[1,0],[0,1]],q5=[1,2,3,4,5].reduce(A=>mul(A,Q),I);
const form=mul([[4,-1],[-1,3]],[[1,2],[2,3]]);
if(form.flat().join()!==q5.map((r,i)=>r.map((x,j)=>x-I[i][j])).flat().join()||form.flat().join()!=='2,5,5,7')throw Error('lattice');
console.log(JSON.stringify({CRT:S,seedData:T,coverSize:seen.size,periodLattice:form},null,2));
