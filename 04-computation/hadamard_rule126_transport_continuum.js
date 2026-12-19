const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});

const alive=(v)=>{const seen=new Set([v]),L=[v];for(let u of L)for(const [,w]of E[u])if(!seen.has(w)){seen.add(w);L.push(w);}return seen;};
const coreIds=S.map((_,i)=>i).filter(i=>i!==0&&i!==2&&i!==6);
if(coreIds.some(i=>coreIds.some(j=>!alive(i).has(j)))||!E[1].some(([,i])=>i===1)||!alive(0).has(1))throw Error("core");
if([2,6].some(i=>[...alive(i)].some(j=>cross[j]||panel[j])))throw Error("dead");

const abs=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const q=(a=0n,b=0n,d=1n)=>{let h=gcd(gcd(a,b),d);if(d<0n)h=-h;return [a/h,b/h,d/h];};
const plus=([a,b,d],[x,y,e])=>q(a*e+x*d,b*e+y*d,d*e);
const neg=([a,b,d])=>[-a,-b,d],minus=(a,b)=>plus(a,neg(b));
const mul=([a,b,d],[x,y,e])=>q(a*x+17n*b*y,a*y+b*x,d*e);
const div=(a,[x,y,e])=>mul(a,q(e*x,-e*y,x*x-17n*y*y));
const z=a=>!a[0]&&!a[1];
const sign=([a,b])=>!a?(b>0n?1:b<0n?-1:0):!b?(a>0n?1:-1):a>0n===b>0n?(a>0n?1:-1): (a*a>17n*b*b?(a>0n?1:-1):(b>0n?1:-1));
const scale=(t,n)=>[t[0]*n,t[1]*n,t[2]];
const I=S.map((_,i)=>i).filter(i=>i!==0&&i!==2&&i!==6),N=I.length,rho=q(3n,1n,2n);
const A=I.map(j=>I.map(i=>minus(q(BigInt(E[i].filter(([,t])=>t===j).length)),j===i?rho:q())));
const piv=[];let k=0;
for(let j=0;j<N;j++){
 const r=A.findIndex((v,i)=>i>=k&&!z(v[j]));if(r<0)continue;
 [A[k],A[r]]=[A[r],A[k]];const d=A[k][j];A[k]=A[k].map(v=>div(v,d));
 for(let i=0;i<N;i++)if(i!==k){const t=A[i][j];A[i]=A[i].map((v,l)=>minus(v,mul(t,A[k][l])));}
 piv.push(j);k++;
}
if(k!==N-1)throw Error("eigen rank");
const free=I.findIndex((_,j)=>!piv.includes(j)),L=S.map(()=>q());
L[I[free]]=q(1n);for(let i=0;i<k;i++)L[I[piv[i]]]=neg(A[i][free]);
const dot=(v)=>v.reduce((a,b,i)=>plus(a,scale(L[i],b)),q());
if(I.some(i=>sign(L[i])<=0)||!z(minus(dot(cross),dot(panel))))throw Error("mass");
const W=L.map(x=>div(x,dot(cross)));
const D=W.reduce((a,[,,d])=>a/gcd(a,d)*d,1n);
const w=W.map(([a,b,d])=>[a*(D/d),b*(D/d)]);
const sum=v=>v.reduce(([a,b],x,i)=>[a+x*w[i][0],b+x*w[i][1]],[0n,0n]);
const T=(v,b)=>E.map(r=>r.reduce((s,[c,j])=>s+(b===c?v[j]:0n),0n));


const delta=cross.map((x,i)=>x-panel[i]);
const invrho=div(q(1n),rho), pow=[q(1n)];for(let i=1;i<=25;i++)pow.push(mul(pow[i-1],invrho));
const upP=div(mul(q(2n),pow[3]),minus(rho,q(1n))), upN=plus(upP,mul(q(2n),pow[2]));
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const toPair=(a)=>{if(K%a[2])throw Error("denom");return [a[0]*(K/a[2]),a[1]*(K/a[2])];};
// All denominator powers stay bounded: rho has norm -2.
const K=(1n<<50n)*D*(17n-rho[0]**2n)*(3n);
const kg=K/D;
function residual(v,len,val){
 let w=val.toString(2).padStart(len,"0"),t=w.replace(/^1+/,"1");
 if(t==="1")return [toPair(mul(upP,rho)), toPair(mul(upN,rho))];
 if(w[0]==="0"||t.length>=4||t==="100"){
  const [a,b]=sum(v), pair=[a*kg,b*kg];return sign(pair)>0?[pair,[0n,0n]]: [[0n,0n],[-pair[0],-pair[1]]];
 }
 const [p0,q0]=residual(T(v,0),len+1,val*2),[p1,q1]=residual(T(v,1),len+1,val*2+1);
 // Dividing by rho = (sqrt(17)-3)/4, in the fixed denominator.
 const sh=([a,b])=>{if((-3n*a+17n*b)%4n||(a-3n*b)%4n)throw Error("division");return [(-3n*a+17n*b)/4n,(a-3n*b)/4n];};
 return [sh(add(p0,p1)),sh(add(q0,q1))];
}

const zero=[0n,0n], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
function profile(A,B,C,h){
 const n=A.length, p=[zero],q=[zero],u=[zero],left=C.slice();
 for(let i=0;i<n;i++){p.push(add(p[i],A[i]));q.push(add(q[i],B[i]));u.push(add(u[i],C[i]));if(sign(sub(p[i+1],q[i+1]))<0)throw Error("CDF");}
 if(sign(sub(p[n],q[n])))throw Error("mass");
 const tree=Array(n+1).fill(zero),prev=Array.from({length:n+1},(_,i)=>i);
 function find(i){let j=i;while(prev[j]!==j)j=prev[j];while(prev[i]!==i){const z=prev[i];prev[i]=j;i=z;}return j;}
 function inc(i,z){for(;i<=n;i+=i&-i)tree[i]=add(tree[i],z);}
 function cum(i){let z=zero;for(;i;i-=i&-i)z=add(z,tree[i]);return z;}
 for(let i=1;i<=n;i++)if(!sign(left[i-1]))prev[i]=find(i-1);
 for(let i=-1;i<n;i++){
  const a=i+1,b=Math.min(n,i+h+1),margin=sub(q[b],p[a]);if(sign(margin)<0)return null;
  let need=sub(sub(u[b],u[a]),add(margin,sub(cum(b),cum(a))));
  while(sign(need)>0){const j=find(b);if(j<=a)throw Error("cap");
   const z=sign(sub(need,left[j-1]))<0?need:left[j-1]; left[j-1]=sub(left[j-1],z);inc(j,z);need=sub(need,z);
   if(!sign(left[j-1]))prev[j]=find(j-1);
  }
 }
 return [add(sub(p[n],u[n]),cum(n)),p[n]];
}
function exact(k){
 let U=[cross],V=[panel],W=[delta];for(let j=0;j<k;j++){
   const grow=a=>a.flatMap(v=>[T(v,0),T(v,1)]);U=grow(U);V=grow(V);W=grow(W);
 }
 const scale=v=>sum(v).map(x=>x*kg),A=U.map(scale),B=V.map(scale);
 const C=A.map((a,i)=>{
  const [p,n]=residual(W[i],k,i);
  if(sign(sub(sub(a,B[i]),sub(p,n))))throw Error("signed");
  const c=sub(a,p);if(sign(c)<0)throw Error("capacity");return c;
 });
 const N=1<<k;
 for(const cap of [N*3/16,N/4,N*5/16]){
   const sides=[cap+1,cap-1].map(h=>profile(A,B,C,h));
   const num=([a,b])=>Number(a)+Math.sqrt(17)*Number(b);
   const count=sides.map(([a,d])=>num(a)/num(d));
   const m=1000000n,low=Math.floor(count[0]*Number(m)),high=Math.ceil(count[1]*Number(m));
   if(sign(sub(sides[0][0].map(x=>x*m),sides[0][1].map(x=>x*BigInt(low))))<0 ||
      sign(sub(sides[1][0].map(x=>x*m),sides[1][1].map(x=>x*BigInt(high))))>0)throw Error("round");
   console.log({k,cap:cap/N,lower:low/1e6,upper:high/1e6});
 }
}
exact(12);exact(14);
