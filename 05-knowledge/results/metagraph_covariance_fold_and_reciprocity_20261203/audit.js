"use strict";

function covariancePanel(n) {
 const P=[], id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,full=N-1,tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const refl=x=>tau.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0);
 const cls=new Int32Array(N).fill(-1), C=[], cyc=[];
 function rows(x){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||((x>>id[i][j])&1))a[i]|=1<<j;else a[j]|=1<<i;}return a;}
 for(let x=0;x<N;x++)if(cls[x]<0){let a=rows(x),p=[],k=C.length,g=0;
 function dfs(used){if(p.length===n){let y=0;for(let i=0;i<m;i++){let [j,l]=P[i];y|=((a[p[j]]>>p[l])&1)<<i;}if(cls[y]===-1){cls[y]=k;g++;}else if(cls[y]!==k)throw Error('group');return;}
 let bits=used? a[p.at(-1)]&~used:(1<<n)-1;
 while(bits){let b=bits&-bits;bits^=b;p.push(31-Math.clz32(b));dfs(used|b);p.pop();}}
 dfs(0);C.push(x);let t=n*(n-1)*(n-2)/6;for(let row of a){let d=0;for(;row;row&=row-1)d++;t-=d*(d-1)/2;}cyc.push(t);}

 const deg=Array(n).fill(0);
 for(const [i,j] of P){deg[i]++;deg[j]++;}
 function voltage(x){let r=deg.map(y=>-y);for(let i=0;i<m;i++){let [a,b]=P[i];r[x>>i&1?a:b]+=2;}return r;}
 function positive(r){return r.find(v=>v!==0)>0;}
 const nc=C.map((x,i)=>Math.min(i,cls[refl(x)]));
 const groups=new Map();
 for(let x=0;x<N;x++){
  const orbit=[...new Set([x,x^full,refl(x),refl(x)^full])];
  if(x!==Math.min(...orbit))continue;
  const p=orbit.map(t=>[t,voltage(t)]).filter(([,r])=>positive(r)).sort((a,b)=>a[1].join(',').localeCompare(b[1].join(','))||a[0]-b[0]);
  const [y,v]=p[0],r=v.join(','),rev=v.slice().reverse(),blue=orbit.length===2;
  let type=blue?'blue':r===rev.join(',')?'pal':r===rev.map(a=>-a).join(',')?'anti':'gen';
  let key=type+':'+r; const z=groups.get(key)||[];
  z.push({y,a:nc[cls[y]],b:nc[cls[y^full]],maskA:C[nc[cls[y]]],maskB:C[nc[cls[y^full]]]});groups.set(key,z);
 }

 const tests=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(P[i].some(v=>P[j].includes(v))){
  let [s,t]=[tau[i],tau[j]].sort((a,b)=>a-b);
  if(i<s||i===s&&j<=t)tests.push([i,j,s,t]);
 }
 const word=(x,[i,j,s,t])=>{const a=((x>>i)^(x>>j))&1,b=((x>>s)^(x>>t))&1;return [a+b,a-b];};
 const valid=[]; const h=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(':');
 const pair=(l,r)=>[l,r].sort().join(';');
 for(const [key,L] of groups){const t=key.split(':')[0];
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
   const A=L[i],B=L[j],base=pair(h(A.a,A.b),h(B.a,B.b)),
   cross=pair(h(A.a,B.b),h(B.a,A.b)),pal=pair(h(A.a,B.a),h(A.b,B.b));
   if(base===cross&&(t!=='pal'||base===pal))continue;
   const a=tests.map(q=>word(A.y,q)),b=tests.map(q=>word(B.y,q));
   if(a.every((v,k)=>v[0]===b[k][0]))valid.push([a.map(v=>v[1]),b.map(v=>v[1]),A.y,B.y]);
  }
 }
 const raw=[];
 for(let i=0;i<tests.length;i++)for(let j=i+1;j<tests.length;j++){
   let code=0n;
   for(let l=0;l<valid.length;l++){const [a,b]=valid[l];if(a[i]*a[j]!==b[i]*b[j])code|=1n<<BigInt(l);}
   if(code)raw.push([code,i,j]);
 }
 const map=new Map();for(const [c,i,j] of raw)if(!map.has(c))map.set(c,[i,j]);
 const panels=[...map.entries()], goal=(1n<<BigInt(valid.length))-1n;
 const checks=valid.map((_,i)=>panels.map(([x],j)=>((x>>BigInt(i))&1n)?j:-1).filter(j=>j>=0));
 if(checks.some(x=>!x.length))throw Error('uncovered');
 const pop=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
 let best=[],u=goal;
 while(u){const gain=panels.map(([x])=>pop(x&u));let i=gain.indexOf(Math.max(...gain));best.push(i);u&=~panels[i][0];}
 let rounds=0;
 function rec(u,L){
  if(!u){if(L.length<best.length)best=L;return;}if(L.length>=best.length-1)return;rounds++;
  const gains=panels.map(([x])=>pop(x&u));
  if(L.length+Math.ceil(pop(u)/Math.max(...gains))>=best.length)return;
  let i=-1;for(let j=0;j<checks.length;j++)if((u>>BigInt(j))&1n&&(i<0||checks[j].length<checks[i].length))i=j;
  for(let t of checks[i].slice().sort((p,q)=>gains[q]-gains[p]))rec(u&~panels[t][0],[...L,t]);
 }
 rec(goal,[]);
 return {n,blind:valid.length,distinctCutMasks:panels.length,covPanel:best.map(i=>panels[i][1].map(j=>tests[j].slice(0,2).map(x=>P[x]))),rounds};
}

function literalFibres(n) {
 const P=[], id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,full=N-1,tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const refl=x=>tau.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0);
 const cls=new Int32Array(N).fill(-1), C=[], cyc=[];
 function rows(x){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||((x>>id[i][j])&1))a[i]|=1<<j;else a[j]|=1<<i;}return a;}
 for(let x=0;x<N;x++)if(cls[x]<0){let a=rows(x),p=[],k=C.length,g=0;
 function dfs(used){if(p.length===n){let y=0;for(let i=0;i<m;i++){let [j,l]=P[i];y|=((a[p[j]]>>p[l])&1)<<i;}if(cls[y]===-1){cls[y]=k;g++;}else if(cls[y]!==k)throw Error('group');return;}
 let bits=used? a[p.at(-1)]&~used:(1<<n)-1;
 while(bits){let b=bits&-bits;bits^=b;p.push(31-Math.clz32(b));dfs(used|b);p.pop();}}
 dfs(0);C.push(x);let t=n*(n-1)*(n-2)/6;for(let row of a){let d=0;for(;row;row&=row-1)d++;t-=d*(d-1)/2;}cyc.push(t);}

 const cl=id[0][n-1],q=Math.ceil(n/2), pos=i=>Math.min(i,n-1-i);
 const orb=P.map((_,i)=>i).filter(i=>i<=tau[i]), groups=new Map();
 const folded=C.map((x,j)=>Math.min(j,cls[refl(x)]));
 let zero=0,nonzero=0;
 for(let x=0;x<N;x++){
  if(!(x>>cl&1)||x>refl(x))continue;
  let means=0,v=1,b=0,d=Array(q).fill(0), r=Array(n).fill(0),invariant=Array(n).fill(0),edges=[];
  for(const i of orb){
   const j=tau[i],a=(x>>i&1)?1:-1,u=(x>>j&1)?1:-1;
   const [e,f]=P[i], [k,l]=P[j];
   r[e]+=a;r[f]-=a;
   if(i!==j){r[k]+=u;r[l]-=u;}
   if(i===j||a===u){
    invariant[e]+=a;invariant[f]-=a;
    if(i!==j){invariant[k]+=u;invariant[l]-=u;}
   }else{
    b++;const S=pos(e),T=pos(f);d[S]+=a;d[T]-=a;edges.push(a===1?[S,T]:[T,S]);
   }
   means+=((a+u)/2+1)*v;v*=3;
  }
  if(r.some((z,i)=>z-invariant[i]!==d[pos(i)]*(i===n-1-i?2:1)))throw Error('divergence quotient');
  let z=d.find(i=>i!==0),k=means+':'+(z<0?d.map(t=>-t):d).join(',');
  let e=groups.get(k)||{count:0,b,orient:[],zero:!z,d};
  e.count++; if(e.orient.length<3)e.orient.push([x,folded[cls[x]],folded[cls[x^full]],edges]);groups.set(k,e);
 }
 let hist={},zAmb=0,dAmb=0,change=0,max=0,examples={};
 for(let [k,e] of groups){
  const edges=e.orient[0][3];let c=0;
  for(let u=0;u<(1<<e.b);u++){const net=Array(q).fill(0);for(let i=0;i<e.b;i++){const [a,b]=edges[i],w=(u>>i&1)?1:-1;net[a]+=w;net[b]-=w;}
   if(net.join()===e.d.join())c++;
  }
  if(c/(e.zero&&e.b?2:1)!==e.count)throw Error('orientation fibre count');
  hist[e.count]=(hist[e.count]||0)+1;max=Math.max(max,e.count);
  if(e.count<2)continue;
  if(e.zero){zAmb++;if(!examples.zero||e.b<examples.zero.b)examples.zero=e;}else{dAmb++;if(!examples.nonzero||e.b<examples.nonzero.b)examples.nonzero=e;}
  if(e.orient.some(x=>x[1]!==e.orient[0][1]||x[2]!==e.orient[0][2])){change++;if(!examples.change)examples.change=e;}
 }
 return {n,hist,max,zAmb,dAmb,examples,sampledChanged:change};
}
function fastLiteralFibres(n){
 const P=[],id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,cl=id[0][n-1],q=Math.ceil(n/2),pos=i=>Math.min(i,n-1-i);
 const tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const orb=P.map((_,i)=>i).filter(i=>i<=tau[i]).map((i,k)=>[i,tau[i],pos(P[i][0]),pos(P[i][1]),3**k]);
 const groups=new Map();
 const d=Array(q).fill(0);
 for(let x=0;x<N;x++){
  if(!(x>>cl&1))continue;
  let xx=0;for(let i=0;i<m;i++)xx|=((x>>i)&1)<<tau[i];
  if(x>xx)continue;
  let means=0;
  d.fill(0);
  for(const [i,j,S,T,k] of orb){
   const a=x>>i&1,u=x>>j&1;
   if(a!==u){const v=a?1:-1;d[S]+=v;d[T]-=v;}
   means+=(a+u)*k;
  }
  let s=1;for(let v of d)if(v){s=v>0?1:-1;break;}
  let code=0;for(let a of d)code=code*32+(16+s*a);
  const key=means*32**q+code;
  groups.set(key,(groups.get(key)||0)+1);
 }
 let zAmb=0,dAmb=0,hist={},zero=0,largest=0,maxKey=0;
 for(let i=0;i<q;i++)zero=zero*32+16;
 for(const [k,v] of groups){hist[v]=(hist[v]||0)+1;if(v>largest){largest=v;maxKey=k;}if(v>1){if(k%32**q===zero)zAmb++;else dAmb++;}}
 let means=Math.floor(maxKey/32**q),net=maxKey%32**q,edges=[],r=[];
 for(let [i,j,a,b,p] of orb)if(Math.floor(means/p)%3===1)edges.push([a,b]);for(let i=0;i<q;i++){r.unshift(net%32-16);net=Math.floor(net/32);}
 return {n,hist,zAmb,dAmb,largest,groups:groups.size,maxExample:{edges,r}};
}
function primeBoard(mask,n=5){
 const isPrime=p=>{if(p<2)return false;for(let t=2;t*t<=p;t++)if(p%t===0)return false;return true;};
 function leg(a,p){let x=1,b=a%p,t=(p-1)/2;while(t){if(t%2)x=(x*b)%p;b=(b*b)%p;t=Math.floor(t/2);}return x===p-1?-1:x;}
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const desired=(i,j)=>j===i+1?1:((mask>>E.findIndex(([a,b])=>a===i&&b===j))&1?1:-1);
 const ps=[];let last=0;
 for(let j=0;j<n;j++)for(let p=3;p<10000000;p+=4){
  if(p<=last||!isPrime(p)||!ps.every((q,i)=>leg(q,p)===desired(i,j)))continue;
  ps.push(p);last=p;break;
 }
 if(ps.length!==n)throw Error('no primes');
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(leg(ps[j],ps[i])!==-desired(i,j))throw Error('reciprocity check');
 return ps;
}
const cov=[5,6,7].map(covariancePanel);
if(cov.map(r=>r.covPanel.length).join()!=='1,0,2'||cov[2].distinctCutMasks!==67)throw Error('covariance optimum');
const literal=[3,4,5,6,7].map(literalFibres), fast=[3,4,5,6,7,8].map(fastLiteralFibres);
for(let i=0;i<literal.length;i++)if(JSON.stringify(literal[i].hist)!==JSON.stringify(fast[i].hist))throw Error('independent literal census');
if(fast[5].largest!==25||fast[5].zAmb+fast[5].dAmb!==91700)throw Error('size eight literal census');
const primes=[6,35,3,60,21,42].map(mask=>({mask,primes:primeBoard(mask)}));
if(primes[0].primes.join()!=='3,11,19,59,191'||primes[1].primes.join()!=='3,11,83,179,223')throw Error('prime certificates');
console.log(JSON.stringify({cov,literal,fast,primes},null,2));
