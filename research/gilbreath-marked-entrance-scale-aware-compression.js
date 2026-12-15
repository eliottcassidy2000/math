'use strict';

const P=[3,5,7,11,13],Q=15015,I=[0,1,2,3,4,5,5,4,3,2,1,0],U=[1,7,11,13,17,19,23,29],tab=[[155,155,155,341,155],[812,812,120,812,812],[87,211,87,903,87]],F=[];
const gd=(a,b)=>b?gd(b,a%b):a, inv=(a,p)=>Array.from({length:p},(_,j)=>j).find(j=>j*a%p===1);
for(let w=0;w<1024;w++){
 let b=[0],j=0;for(let t of I)b.push(b.at(-1)+(t?(w>>j++&1?t:-t):0));
 let z=b.map(v=>v-Math.min(...b)),T=z.reduce((s,x)=>s+x);
 let M=P.map((p,k)=>Array.from({length:p},(_,u)=>Array.from({length:p},(_,s)=>{
 let out=0;for(let m=0;m<p;m++){let c=0,S=1;for(let x of z){c=(c+2*(m+s*x))%p;S|=1<<c}
 if(k<2 ? !(S>>(p-u)%p&1):S!==(1<<p)-1)out|=1<<m}return out;
 })));F.push({w,T,M});
}
const vals=[],summ=[],ledgers=[];
for(const u of U){
 const C=Array.from({length:15},(_,r)=>Array.from({length:8},(_,mask)=>{
 let w0=tab[r*inv(u,3)%3][r*inv(u,5)%5];
 const V=F.filter(({M})=>[0,1,2,3,4].every(i=>i<2?M[i][u%P[i]][r%P[i]]:M[i][0][mask>>(i-2)&1?0:1]));
 if(V.some(v=>v.w!==w0&&v.T<=F[w0].T)||!V.some(v=>v.w===w0))throw Error("min word");
 return [w0,V.filter(v=>v.w!==w0)];
 }));
 let miss=new Set(),tie=new Set(),picks=new Map(),Ms=[],wpairs=0, ledger=new Map();
 for(let r=1;r<=Q;r++){
 const g=gd(r,Q),mask=[7,11,13].reduce((v,p,i)=>v+(r%p===0?1<<i:0),0);
 const [w0,V]=C[r%15][mask], T0=F[w0].T;
 const M=F[w0].M;
 function minm(W,upper){const a=W.M.map((m,i)=>m[i<2?u%P[i]:0][r%P[i]]);
 for(let q=g;q<=upper;q+=g)if(a.every((x,i)=>x>>(q%P[i])&1))return q;
 return Infinity}
 const m0=minm(F[w0],Q);if(!isFinite(m0))throw Error("unrealizable");Ms.push(m0);
 for(const b of V){
 const D=b.T-T0,lim=m0-Math.ceil(r*D/13);if(lim<g)continue;
 const m=minm(b,lim);if(!isFinite(m))continue;
 wpairs++;
 const n=13*(m0-m);
 for(let s=r;s*D<=n;s+=Q){
  const v=2*(s*b.T+13*m), from=2*(s*T0+13*m0);
  if(v<from)miss.add(s);else tie.add(s);
  if(!picks.has(s)||picks.get(s)[0]>v)picks.set(s,[v,from,b.w,w0,m,m0]);
  let prev=ledger.get(s)??[from,[w0]];if(v<prev[0])ledger.set(s,[v,[b.w]]);else if(v===prev[0])ledger.set(s,[v,[...prev[1],b.w]]);
 }
 }
 }
 const lastMiss=Math.max(...miss), tied=[...tie].filter(x=>!miss.has(x)).sort((a,b)=>a-b), lastTie=tied.at(-1)??0;
 const last=Math.max(lastMiss,lastTie),period=P.map(p=>{let j=Ms.findIndex((m,i)=>m!==Ms[(i+Q/p)%Q]);return [p,j+1,Ms[j],Ms[(j+Q/p)%Q]]});
 summ.push({u,miss:miss.size,ties:tied,lastMiss,last,lastWitness:picks.get(last),lastStrict:picks.get(lastMiss),pairs:wpairs,period:period.map(a=>a[1])});vals.push(Ms);ledgers.push(ledger);
}

function sets(s){return U.map((u,i)=>ledgers[i].get(s)?.[1]??[tab[s*inv(u,3)%3][s*inv(u,5)%5]])}
function need(R){let M=new Map();for(let i=0;i<8;i++)for(let w of R[i])M.set(w,(M.get(w)??0)|(1<<i));let dp=new Uint8Array(256);dp.fill(20);dp[0]=0;for(const m of M.values())for(let j=255;j>=0;j--)dp[j|m]=Math.min(dp[j|m],1+dp[j]);return dp[255]}
let special=[...new Set(ledgers.flatMap(a=>[...a.keys()]))].sort((a,b)=>a-b),h={},max=0,w=[],early=[];
for(let s of special){let R=sets(s),n=need(R);h[n]=(h[n]??0)+1;if(n>max){max=n;w=[]}if(n===max)w.push([s,R]);}
let normal=Array.from({length:15},(_,i)=>need(sets(150000+i))), exceptional=special.filter(s=>need(sets(s))>normal[s%15]);
if(max!==7||special.length!==242||w.map(a=>a[0]).join()!=="1,2,7,11,13,22,26,91,143,286"||normal.join()!=="1,5,5,2,5,2,2,5,5,2,2,5,2,5,5")throw Error("certificate");console.log({max,w,h,normal,nspecial:special.length});
