
function data(n,m){
 const A=new Uint16Array(n);let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b++){if((m>>b)&1)A[i]|=1<<j;else A[j]|=1<<i;}
 return A;
}
function profiles(A) {
 const n=A.length,U=(1<<n)-1, dp=(A)=>{
  const D=new Int32Array((U+1)*n);
  for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(D[s*n+i]){let x=A[i]&~s;while(x){let j=x&-x;x^=j;D[(s|j)*n+31-Math.clz32(j)]+=D[s*n+i];}}
  return D;
 };
 const B=dp(Array.from(A,(_,i)=>A.reduce((z,v,j)=>z|((v>>i&1)<<j),0))),E=dp(A),h=Int32Array.from({length:U+1},(_,s)=>s?E.slice(s*n,(s+1)*n).reduce((a,b)=>a+b):1);
 const W=new Int32Array(U+1);
 for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){W[s]+=h[t]*h[s^t];if(!t)break;}
 return Array.from(A,(_,i)=>{
  let x=0,y=0,d=0;for(let s=1;s<=U;s++)if(s>>i&1){x+=B[s*n+i]*h[U^s];y+=E[s*n+i]*h[U^s];d+=B[s*n+i]*W[U^s];}
  return [x,y,d,E[U*n+i]];
 });
}
function signChecker(P,ex){
 const n=P.length,pre=n>>1;
 function recur(i,j,x,y,z,q,v){if(i===j)return [[x,y,z,q,v]];return [-1,0,1].flatMap(k=>recur(i+1,j,x+k*P[i][0],y+k*P[i][1],z+k*P[i][2],q+k*P[i][3],[...v,k]));}
 const X=recur(0,pre,0,0,0,0,[]),Y=recur(pre,n,0,0,0,0,[]);
 const key=(x,y,q)=>x+','+y+(ex?','+q:'');
 const bank=new Map;
 for(const [x,y,z,q,v] of X){const s=key(x,y,q);const z0=bank.get(s)||[];if(z0.every(t=>t[0]!==z))bank.set(s,z0.length===2?z0:[...z0,[z,v]]);}
 for(const [x,y,z,q,v] of Y){const u=bank.get(key(-x,-y,-q))?.find(t=>t[0]+z!==0);if(u)return {signs:[...u[1],...v],amplitude:u[0]+z};}
}

function block(A){
 const n=A.length,U=(1<<n)-1, DP=new Int32Array((U+1)*n);
 for(let i=0;i<n;i++)DP[(1<<i)*n+i]=1;
 for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(DP[s*n+i]){let x=A[i]&~s;while(x){let j=x&-x;x^=j;DP[(s|j)*n+31-Math.clz32(j)]+=DP[s*n+i];}}
 const h=Int32Array.from({length:U+1},(_,s)=>s?DP.slice(s*n,(s+1)*n).reduce((a,b)=>a+b):1);
 const w=new Int32Array(U+1);
 for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){w[s]+=h[t]*h[s^t];if(!t)break;}
 let W=0;for(let t=U;;t=(t-1)&U){W+=h[t]*w[U^t];if(!t)break;}
 const D=Array.from({length:n},(_,i)=>{let a=0;for(let s=1;s<=U;s++)if(s>>i&1)a+=DP[s*n+i]*w[U^s];return a;});
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const g=gcd(W,w[U]),digits=D.map(x=>x/D.reduce(gcd,0));const a=W/g,b=w[U]/g,ring=new Set();let S=new Set([0]);
 if(a>U+1)return {a,b,digits,g,c:0,res:0,W,W2:w[U],D};
 for(const d of digits)S=new Set([...S].flatMap(x=>[x,x+d]));
 for(const x of S)ring.add(x%a);
 let c=0,count=1,last=-2,span=[];
 for(const x of [...S].sort((a,b)=>a-b)){if(x===last+1)count++;else count=1;if(count>c){c=count;span=[x-c+1,x];}last=x;}
 return {a,b,digits,g,c,res:ring.size,W,W2:w[U],D,span};
}

const filter=[116,101,248,163,42,64,152,51], sig=[1,-1,0,1,0,0,0,-1], G=[42,32,27,2,43,12,63];
const insist=(x,m)=>{if(!x)throw Error(m);};
const pr=profiles(filter);
const dp=Array.from({length:4},(_,j)=>pr.reduce((a,r,i)=>a+sig[i]*r[j],0));
insist(dp.join()==='0,0,12,0','filter');
const b=block(G);
insist(b.W2===432&&b.W===4293&&b.D.join()==='540,915,333,951,387,519,216','digit board');
const signed=new Map([[0,[]]]);
for(const a of b.D.map(x=>x/3)){
 const now=new Map(signed);signed.clear();
 for(const [v,w] of now)for(const e of [-1,0,1])signed.set(v+e*a,[...w,e]);
}
const r=Array(159).fill(null);
for(const [v] of signed){let k=(v%159+159)%159;if(r[k]===null||Math.abs(v)<Math.abs(r[k]))r[k]=v;}
insist(r.every(x=>x!==null&&Math.abs(x)<=79),'residue coverage');
for(let j=-81;j<=81;j++)insist(signed.has(j),'terminal digit set');
function select(N,k){
 N=BigInt(N);const out=[];let B=16n**BigInt(k-1),y=N;
 for(let j=k;j>=1;j--){
  insist(y>=-81n*B&&y<=81n*B,'selector domain');
  if(j===1){out.push(Number(y));break;}
  const c=r.find(x=>(y-B*BigInt(x))%159n===0n);
  out.push(c);y=(y-B*BigInt(c))/159n;B/=16n;
 }
 const read=out.reduce((a,x,i)=>a+BigInt(x)*159n**BigInt(i)*16n**BigInt(k-1-i),0n);
 insist(read===N&&out.every(x=>signed.has(x)),'exact decoding');
 return {digits:out,contacts:out.map(x=>signed.get(x))};
}
for(let k=1;k<9;k++)for(const u of [-81n,-14n,-1n,0n,1n,14n,81n])select(u*16n**BigInt(k-1),k);
const big=select(160626866400n,9);
function full(tail,win,flip){
 const n=filter.length+tail.length+3,A=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i]|=1<<j;
 const last=n-2,apex=n-1;
 function set(i,j,x){if(x){A[i]|=1<<j;A[j]&=~(1<<i);}else{A[j]|=1<<i;A[i]&=~(1<<j);}}
 set(last,0,1);
 for(const [T,start] of [[filter,1],[tail,1+filter.length]])
  for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)set(start+i,start+j,!!(T[i]>>j&1));
 for(let i=0;i<filter.length;i++)set(apex,1+i,flip?sig[i]>0:sig[i]<0);
 for(let i=0;i<tail.length;i++)set(apex,1+filter.length+i,!!(win>>i&1));
 const U=(1<<n)-1,D=new Float64Array((U+1)*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<U;s++){let u=s;while(u){const w=u&-u;u^=w;const i=31-Math.clz32(w),g=D[s*n+i];if(!g)continue;let t=A[i]&~s;while(t){let j=t&-t;t^=j;D[(s|j)*n+31-Math.clz32(j)]+=g;}}}
 const h=D.slice(U*n).reduce((a,b)=>a+b);insist(Number.isSafeInteger(h),'exact integer');return h;
}
const diff=(q,x)=>full(q,x,true)-full(q,x,false);
const tiny=[6,4,0];
let d0=diff(tiny,0);
for(let m=0;m<8;m++){let v=0;for(let j=0;j<3;j++)if(m>>j&1)v+=3**j*2**(2-j);const d=diff(tiny,m)-d0;insist(d===-24*v,'direct chain count '+m+' '+d+' '+v);}
const row=1|2|8|32, D0=diff(G,0), D1=diff(G,row);
const expected=-24*b.D.reduce((a,v,j)=>a+(row>>j&1)*v,0);
insist(D1-D0===expected,'direct nontransitive digit block count '+(D1-D0)+' '+expected);

const slack=Array.from({length:159},()=>[0,0]);
function entropy(i,total,z){
 if(i===7){if(Math.abs(total)<=723){const p=slack[(total%159+159)%159];p[0]+=2**z;p[1]=Math.max(p[1],z);}return;}
 for(const d of [-1,0,1])entropy(i+1,total+d*b.D[i]/3,z+(d===0));
}
entropy(0,0,0);
insist(slack.every(([s,z])=>s>=57&&z>=3),'unused paired selectors');
const extra={x:13,y:50,v:6};
const slackBase=[full(G,13,false),full(G,13|64,false),full(G,50,false),full(G,50|64,false)];
insist(slackBase.join()==='65239311,68544903,64564797,67966353','spare baseline gain');
insist(diff(G,13)-diff(G,50)===-72&&diff(G,13|64)-diff(G,50|64)===-72,'retains residual');
console.log({slackBase,minimumPairs:Math.min(...slack.map(x=>x[0])),minimumSpare:Math.min(...slack.map(x=>x[1])),
prefixProfiles:pr,signs:sig,digitProfiles:b.D,gainSample:[D0,D1],selectorFor160626866400:big});
