'use strict';

const rowsToA=(R)=>R.map(r=>R.map((_,i)=>r>>i&1));
const fromA=A=>A.map(r=>r.reduce((s,v,i)=>s+v*2**i,0));
function H(A){const n=A.length,m=1<<n,dp=new Int32Array(n*m);
 for(let i=0;i<n;i++)dp[n*(1<<i)+i]=1;
 for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(s>>i&1){const t=s^(1<<i);for(let j=0;j<n;j++)if((t>>j&1)&&A[j][i])dp[n*s+i]+=dp[n*t+j];}
 return dp.slice(n*(m-1)).reduce((x,y)=>x+y,0);}
const ap=(A,u)=>[...A.map((r,i)=>[...r,1-(u>>i&1)]),[...A.map((_,i)=>u>>i&1),0]];
const pad=(A,v)=>v===0?A:v===1?[Array.from({length:A.length+1},(_,i)=>+(i>0)),...A.map(r=>[0,...r])]:ap(A,0);
const L=[[16,5,17,7,74,31,175,63],[2,16,3,23,165,79,31,111]];
function one(){
 return L.map(R=>[0,1,2].map(v=>{
  const A=pad(rowsToA(R),v),n=A.length;
  let matches={},vmax=0;
  for(let u=0;u<1<<n;u++){const h=H(ap(A,u));vmax=Math.max(vmax,h);if(h===125||h===127)(matches[h]??=[]).push(u);}
  return {v,R:fromA(A),H:H(A),matches,vmax};
 }));
}

function profile(A){
 const n=A.length,m=(1<<n)-1,k=(m+1)*n,s=new Int32Array(k),e=new Int32Array(k);
 for(let i=0;i<n;i++)s[(1<<i)*n+i]=e[(1<<i)*n+i]=1;
 for(let v=1;v<=m;v++)for(let i=0;i<n;i++)if(v>>i&1){
  const u=v^(1<<i);for(let j=0;j<n;j++)if(u>>j&1){
   s[v*n+i]+=A[i][j]*s[u*n+j];e[v*n+i]+=A[j][i]*e[u*n+j];
  }
 }
 const h=e.slice(m*n).reduce((a,b)=>a+b,0),
 W=Array.from({length:n},()=>Array(n).fill(0)),D=Array(n).fill(0);
 for(let v=1;v<m;v++)for(let i=0;i<n;i++)if(v>>i&1)for(let j=0;j<n;j++)if(!(v>>j&1)){
  const z=e[v*n+i]*s[(m^v)*n+j];W[i][j]+=z;W[j][i]+=z;
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)D[i]+=A[i][j]*W[i][j];
 const F=new Int32Array(m+1);F[0]=h;
 for(let u=1;u<=m;u++){const bit=u&-u,i=31-Math.clz32(bit),v=u^bit;let w=D[i];for(let j=0;j<n;j++)if(v>>j&1)w-=W[i][j];F[u]=F[v]+w;}
 return {h,F,s,e};
}
function two(target) {
 return L.map(R=>{const A=rowsToA(R),{F}=profile(A);let pass=0,N=0,hits=[];
  for(let u=0;u<256;u++)if(F[u]<=target){pass++;const B=ap(A,u),{F:G}=profile(B);
    for(let v=0;v<512;v++){N++;if(G[v]===target)hits.push({u,v,mid:F[u],R:fromA(ap(B,v))});}}
  return {pass,N,num:hits.length,hits:hits.slice(0,20)};
 });
}

const a=require('node:assert/strict');
a.deepEqual(L.map(R=>H(rowsToA(R))),[63,63]);
a.deepEqual(one().map(q=>q.map(z=>z.matches)),[[{127:[23]},{127:[46]},{127:[279]}],[{127:[15]},{127:[30]},{127:[271]}]]);
a.deepEqual(two(125).map(x=>[x.pass,x.N,x.num]),[[10,5120,0],[10,5120,0]]);
const out=two(127);
a.deepEqual(out.map(x=>x.hits.map(t=>[t.u,t.v])),[[[0,279],[23,0],[23,511],[255,23]],[[0,271],[15,0],[15,511],[255,15]]]);
function reach(A,t,k){
 const passes=Array(k).fill(0),hits=[];
 function go(B,W){
  const {F}=profile(B);
  for(let i=0;i<F.length;i++)if(F[i]<=t){
   passes[W.length]++;
   if(F[i]===t)hits.push([...W,i]);
   if(W.length+1<k)go(ap(B,i),[...W,i]);
  }
 }
 go(A,[]);return {passes,hits};
}
for(const [i,u] of [[0,23],[1,15]]){
 const T=ap(rowsToA(L[i]),u);a.deepEqual(reach(T,255,2),{passes:[11,42],hits:[]});
}
const orig=rowsToA(L[0]),V=[0,1,2,3,4,6,7],B=V.map(i=>V.map(j=>orig[i][j]));
const {h,F}=profile(B);
a.deepEqual([h,...[31,27,15,11,34].map(i=>F[i])],[37,63,127,73,125,249]);
for(const [u,t,v] of [[11,249,251],[27,253,255]])for(const x of [t,v])a.equal(reach(ap(B,u),x,3).hits.length,0);
function listPaths(A){const n=A.length,m=(1<<n)-1,P=[];
 function go(v,s){if(s===m){P.push(v.join(''));return}for(let i=0;i<n;i++)if(!(s>>i&1)&&(!v.length||A[v.at(-1)][i]))go([...v,i],s|1<<i);}
 go([],0);return P;}
const T=ap(orig,23),orph=listPaths(T).filter(s=>{const k=s.indexOf('8');return k>0&&k<s.length-1&&!orig[+s[k-1]][+s[k+1]];});
a.deepEqual(orph,['384675120','538467120','675384120','738465120','753846120']);
a.equal(listPaths(orig).filter(p=>[...p].some((x,j)=>j&&(23>>+p[j-1]&1)&&!(23>>+x&1))).length,59);
for(const r of L){const A=rowsToA(r);for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 A[i][j]^=1;A[j][i]^=1;a.equal(H(A)===125,false);A[i][j]^=1;A[j][i]^=1;
}}
let S=T;for(let j=1;j<=4;j++){a.equal(H(S),1+63*2**j);S=ap(S,23);}
console.log('Verified the complete bounded induced-extension tests and the reusable minus ray.');
