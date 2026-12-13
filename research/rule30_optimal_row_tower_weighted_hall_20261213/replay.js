"use strict";
// Early bootstrap and n=14..23 census adapted from the pinned Euclid note.
function make(n,code){const A=Array.from({length:n},()=>new Uint8Array(n));let t=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++){A[i][j]=Math.floor(code/2**t++)&1;A[j][i]=1-A[i][j];}return A;}
function id(n,code){const A=make(n,code),v=Array.from({length:n},(_,i)=>i),s=A.map(x=>x.reduce((a,b)=>a+b));let best=Infinity,ways=0;
 const bins=Array.from({length:n},(_,k)=>v.filter(i=>s[i]===k));
 function go(P,groups){if(!groups.length){let x=0,t=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++)x+=A[P[i]][P[j]]*2**t++;if(x<best){best=x;ways=1;}else if(x===best)ways++;return;}
 const [G,...rest]=groups;if(!G.length)return go(P,rest);for(const v of G)go([...P,v],[G.filter(w=>w!==v),...rest]);}
 go([],bins);return [best,ways];}

function patterns(N){
 const w=4*(N-1)+1, S=new Set();
 for(let x=0;x<2**w;x++){
 let b=Array.from({length:w},(_,i)=>x>>i&1),P=[];
 for(let t=0;t<N;t++){
 const c=2*(N-1),L=c-t,R=c+t;
 P.push((t<2?b.slice(L,R+1):[b[L],b[L+1],b[R-1],b[R]]).reduce((s,y,i)=>s|(y<<i),0));
 if(t+1<N)b=b.map((y,i)=>(b[i-1]??0)^(y|(b[i+1]??0)));
 }
 S.add(P.join(","));
 }return S;
}

function boots(h){
 const stages=[new Map([["0",0],["1",1<<6]])],slot=[[0,4,6,10,18,19,21,25],[0,1,2,3,4,5,6,8]],one=new Map();
 for(let a=0;a<2;a++)for(let b=0;b<8;b++)one.set(a+","+b,(a<<6)|(slot[a][b]<<10));
 stages.push(one);
 const info=[];
 for(let t=2;t<=h;t++){
 const n=t+5,k=(n-1)*(n-2)/2, prev=stages.at(-1), cur=new Map(),cache=new Map();
 const demands=[...patterns(t+1)].sort().map(key=>({key,pre:key.slice(0,key.lastIndexOf(","))}));
 for(const D of demands){
 if(cache.has(D.pre))continue;
 const opt=new Map(), old=prev.get(D.pre);if(old===undefined)throw Error(D.pre);
 for(let x=0;x<1<<(n-1);x++){const w=old+x*2**k,[c,a]=id(n,w);if(a===1&&!opt.has(c))opt.set(c,w);}
 cache.set(D.pre,opt);
 }
 demands.sort((a,b)=>cache.get(a.pre).size-cache.get(b.pre).size);
 const mate=new Map();
 function aug(D,S){for(const [c,w] of cache.get(D.pre)){if(S.has(c))continue;S.add(c);
 if(!mate.has(c)||aug(mate.get(c),S)){mate.set(c,D);cur.set(D.key,w);return true;}}return false;}
 let matched=0;for(const D of demands)if(aug(D,new Set()))matched++;
 info.push([t,demands.length,matched,new Set([...cache.values()].flatMap(m=>[...m.keys()])).size]);
 if(matched!==demands.length)break;
 stages.push(cur);
 }
 return {info,stages};
}
const {info,stages}=boots(3);
if(JSON.stringify(info)!=="[[2,160,160,365],[3,1408,1408,6161]]")throw Error(JSON.stringify(info));
for(let t=0;t<stages.length;t++){
 const cur=stages[t],classes=new Set(),n=t+5;
 if(cur.size!==patterns(t+1).size)throw Error("missing history");
 for(const [key,w] of cur){
  const [c,a]=id(n,w);
  if(a!==1||classes.has(c))throw Error("class or rigidity");
  classes.add(c);
  if(t){const low=2**((n-1)*(n-2)/2);if(w%low!==stages[t-1].get(key.slice(0,key.lastIndexOf(","))))throw Error("nesting");}
 }
}
console.log(info);

function minWeight(n){
 const C=Array.from({length:n+1},()=>Array(n+1).fill(0));
 for(let i=0;i<=n;i++){C[i][0]=C[i][i]=1;for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j]}
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let L=1;for(let j=2;j<=n+1;j++)L=L/gcd(L,j)*j;
 const tri=s=>s*(s-1)/2,T=tri(n);
 let best=Infinity,bh=null,count=0;
 const H=Array(n+1).fill(0);
 function score(){
 let c=0;
 for(let k=0;k<=n;k++){
  const fixed=(k?H[k-1]:0);
  if(fixed>k||k>n-H[k])continue;
  function f(j,left,up,u,m){
   if(j===n+1){if(!left)c+=m*(L/u);return}
   let a=0,b=Math.min(H[j],left);
   if(j===k-1)a=b=H[j];else if(j===k)b=0;
   for(let x=a;x<=b&&x<=left;x++)f(j+1,left-x,H[j]-x,u+ +(x+up+ +(j===k)===1),m*C[H[j]][x]);
  }
  f(0,k,0,0,1);
 }
 count++;
 if(c<best){best=c;bh=H.slice(0,n)}
 }
 function go(k,s,w){
 if(k===n){if(s===n&&w===T)score();return}
 for(let b=0;b<=n-s;b++){
  let u=s+b,v=w+k*b;
  if(v<tri(u)||v>T||v+(k+1)*(n-u)>T||v+(n-1)*(n-u)<T)continue;
  H[k]=b;go(k+1,u,v);
 }
 }
 go(0,0,0);return {best,L,bh,count};
}
function minTickets(n) {
 const C=Array.from({length:n+1},()=>Array(n+1).fill(0));
 for(let i=0;i<=n;i++){C[i][0]=C[i][i]=1;for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j]}
 const tri=s=>s*(s-1)/2,T=tri(n),memo=new Map();
 function ways(k,a,b){
   const m=n-a-b,r=k-a;
   return r>=0&&r<=m?C[m][r]:0;
 }
 function go(k,s,w,a){
  if(k===n)return s===n&&w===T?[ways(n,a,0),[]]:[Infinity,[]];
  const key=[k,s,w,a].join(",");if(memo.has(key))return memo.get(key);
  let best=[Infinity,[]];
  for(let b=0;b<=n-s;b++){
   let u=s+b,v=w+k*b;
   if(v<tri(u)||v>T||v+(k+1)*(n-u)>T||v+(n-1)*(n-u)<T)continue;
   let [c,h]=go(k+1,u,v,b);c+=ways(k,a,b);
   if(c<best[0])best=[c,[b,...h]];
  }
  memo.set(key,best);return best;
 }
 return go(0,0,0,0);
}
for(const [n,num,den,histograms] of [[8,33642,2520,167],[9,52272,2520,490]]) {
 const r=minWeight(n);
 if(r.best!==num||r.L!==den||r.count!==histograms||r.best<12*r.L)throw Error(JSON.stringify(r));
 console.log("weighted parent order",n,r);
}
for(const [n,b] of [[10,136],[11,254],[12,438],[13,858]]){
 const [m,H]=minTickets(n);
 if(m!==b||m<12*(n+1))throw Error(JSON.stringify([n,m,H]));
 console.log("unweighted tickets",n,m);
}
function badScoreHist(n,lim=16*(n+1)){
const C=Array.from({length:n+1},()=>Array(n+1).fill(0));for(let i=0;i<=n;i++){C[i][0]=C[i][i]=1;for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}
const tri=s=>s*(s-1)/2,T=tri(n), mem=new Map();
function go(k,s,w,prev){
 if(k===n){if(s!==n||w!==T)return null;return lim>1?[]:null;}
 const key=[k,s,w,prev].join(",");if(mem.has(key))return null;
 for(let x=0;x<=n-s;x++){
 const M=n-prev-x,R=k-prev; // if prev+x>n impossible, already prevented by previous counts
 if(M>=0&&R>=0&&R<=M&&C[M][R]>=lim)continue;
 const S=s+x,W=w+k*x;if(W<tri(S)||W>T||W+(k+1)*(n-S)>T||W+(n-1)*(n-S)<T)continue;
 const ret=go(k+1,S,W,x);if(ret)return [x,...ret];
 }
 mem.set(key,1);return null;
}
return go(0,0,0,0);
}
for(let n=14;n<=23;n++)if(badScoreHist(n,12*(n+1)))throw Error("unresolved degree histogram "+n);
if(!badScoreHist(13,12*14))throw Error("missing threshold witness");

console.log("verified weighted Hall bridge, orders 8 through 23");

const orderFive=new Set(Array.from({length:1024},(_,w)=>id(5,w)[0]));
if(orderFive.size!==12||patterns(2).size!==16)throw Error('incorrect lower bound');
console.log('sharp offset:',patterns(2).size,'histories but',orderFive.size,'order-five classes');
