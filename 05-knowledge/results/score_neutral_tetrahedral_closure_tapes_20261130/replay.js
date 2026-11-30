'use strict';
const A=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i);
const choose3=n=>n*(n-1)*(n-2)/6;
function make(n,ar){return R(n).map(i=>R(n).map(j=>i===j?false:i<j?ar(i,j):!ar(j,i)));}
function scores(M){return M.map(r=>r.filter(Boolean).length);}
function cycles(M,k){let n=M.length,ans=0;
for(let i=0;i<n;i++){function go(x,p){
 if(p.length===k){if(M[x][i])ans++;return;}
 for(let j=i+1;j<n;j++)if(M[x][j]&&!p.includes(j))go(j,[...p,j]);
 }go(i,[i]);}return ans;}
function path(M,p){A.equal(p.length,M.length);A.equal(new Set(p).size,p.length);A(p.slice(1).every((v,j)=>M[p[j]][v]));}
function mask(M){return M.map(r=>r.reduce((a,b,j)=>b?a|1<<j:a,0));}
function hp(a){let n=a.length,M=1<<n,d=new Float64Array(M*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<M;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(M-1)*n+j];return h}

function filler(x,c){
 let z=[];
 while(x>=14){let b=0,w=b=>b**3+3*c*b;
  while(w(b+1)<=x-7)b++;if(!b)break;z.push(3*b);x-=w(b);
 }
 if(c===2&&x%2){A(x>=7);x-=7;z.push(3);}
 return [...z,...R(x/c).map(()=>1)];
}
function fill(z){return z.map(s=>s===1?[[false]]:make(s,(i,j)=>Math.floor(j/(s/3))-Math.floor(i/(s/3))!==2));}
function ordinal(xs){let v=xs.flatMap((x,k)=>R(x.length).map(i=>[k,i]));return make(v.length,(i,j)=>v[i][0]!==v[j][0]||xs[v[i][0]][v[i][1]][v[j][1]]);}
function portal(T){let m=T.length;return make(m+2,(i,j)=>j<m?T[i][j]:i>=m?true:j===m?i===m-1:i!==0);}
function witness(m,i,j){let x=m,y=m+1;return [...R(m-j).map(a=>j+a),x,...R(j-i-1).map(a=>i+a+1),y,...R(i+1)];}
let nTests=0;
for(let m=3;m<=7;m++){
 let base=2*choose3(m+1)+4*m+2,t=3;while(choose3(t)<base+7)t++;
 let f=fill(filler(choose3(t)-base,2)),free=[];
 for(let i=0;i<m;i++)for(let j=i+2;j<m;j++)free.push([i,j]);
 let C=(flip)=>make(2*m,(i,j)=>{
  let a=i/2|0,b=j/2|0;
  if(a===b)return true;
  let pos=flip===free.findIndex(([x,y])=>x===a&&y===b)&&flip>=0;
  return pos===((i&1)===(j&1));
 });
 const board=k=>portal(ordinal([[[false]],C(k),...f,[[false]]]));
 let M=board(-1),N=M.length;
 A.equal(cycles(M,3),choose3(t));
 let S=scores(M);
 for(let k=0;k<free.length;k++){
  let P=board(k),[a,b]=free[k],dif=0;
  A.deepEqual(scores(P),S);A.equal(cycles(P,3),choose3(t));
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(P[i][j]!==M[i][j])dif++;
  A.equal(dif,4);if(m===4&&a===0&&b===2)A.equal(cycles(M,4)-cycles(P,4),8);
  for(let [i,j] of free){i=1+2*i;j=1+2*j;let q=witness(N-2,i,j);
   path(P,q);A.equal(P[i][j],i===1+2*a&&j===1+2*b);nTests++;}
 }
}
console.log(nTests+' calibrated dense tape frame checks and a trace-four difference of eight.');
function module(b){
 const rev=new Set(['0,1','1,2','2,3','0,3']);
 const old=new Set(['0,1','1,2','2,3','0,2','1,3','2,4','3,4']);
 return make(5,(i,j)=>old.has(i+','+j)!==(b&&rev.has(i+','+j)));
}
for(let L=1;L<=4;L++){
 let t=3;while(choose3(t)<10*L)t++;let f=fill(filler(choose3(t)-10*L,1));
 function G(b){let T=ordinal([...R(L).map(i=>module(Boolean(b>>i&1))),...f]);return make(T.length+2,(i,j)=>i===0?j===1:i===1?true:T[i-2][j-2]);}
 let H=G(0),n=H.length;
 for(let b=0;b<1<<L;b++){
 let M=G(b);A.equal(cycles(M,3),choose3(t));A.deepEqual(scores(M),scores(H));
 let perm=R(n).map(i=>{if(i<2||i>=2+5*L)return i;let v=i-2,k=v/5|0,w=v%5;return b>>k&1&&w<4?2+5*k+(w^1):i;});
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)A.equal(M[perm[i]][perm[j]],H[i][j]);
 for(let k=0;k<L;k++){
  let w=i=>[0,2,4,1,3].map(x=>x+2+5*i),a=2+5*k;
  let p=[a,a+2,a+4,...R(L-k-1).flatMap(j=>w(k+j+1)),...R(n-2-5*L).map(i=>i+2+5*L),0,1,...R(k).flatMap(w),a+1,a+3];
  path(M,p);A.equal(M[a+3][a],!(b>>k&1));
 }
 }
}
console.log('All isomorphism maps, closure values, and tetrahedral targets checked for up to four gates.');
let u=[14,20,24,18,1],v=[22,12,24,17,2];
const from=z=>z.map(r=>R(z.length).map(i=>Boolean(r>>i&1)));
A.deepEqual(scores(from(u)),[3,2,2,2,1]);A.deepEqual(scores(from(u)),scores(from(v)));
for(let z of [u,v]){let M=from(z);path(M,R(5));A.equal(cycles(M,3),4);A.equal(cycles(M,4),3);}
A.equal(cycles(from(u),5),3);A.equal(cycles(from(v),5),2);
function blow(a,k){let z=[0,1,...R(k).map(()=>2),3,4];return make(z.length,(i,j)=>z[i]===z[j]||Boolean(a[z[i]]>>z[j]&1));}
for(let k=1;k<=8;k++)for(let [Z,e] of [[u,5],[v,4]]){let M=blow(Z,k);
 A.equal(hp(mask(M)),2*3**k+e*2**k-1);A.equal(cycles(M,3),2+2*k);path(M,R(M.length));
}
console.log('Preserved four- and three-cycle totals at 15 -> 13; explicit clone formulas replayed through k=8.');
