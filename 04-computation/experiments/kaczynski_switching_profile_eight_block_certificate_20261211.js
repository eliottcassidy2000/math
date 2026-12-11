
function bank(k){
 const p=Array.from({length:k},(_,i)=>i),dist=new Map(),T=[],Q=[];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)for(let l=j+1;l<k;l++){T.push([i,j,l]);for(let w=l+1;w<k;w++)Q.push([i,j,l,w]);}
 function rec(d){
  if(d<k){for(let i=d;i<k;i++){[p[d],p[i]]=[p[i],p[d]];rec(d+1);[p[d],p[i]]=[p[i],p[d]];}return;}
  const s=(i,j)=>p[i]<p[j]?1:-1;
  let a=0,b=0;
  for(const [i,j,l] of T)a+=s(i,j)*s(j,l)*s(i,l);
  for(const [i,j,l,w] of Q)if(s(i,j)*s(j,l)*s(l,w)*s(i,w)===1&&s(i,j)*s(j,w)*s(l,w)*s(i,l)===1)b++;
  const t=a+","+b;dist.set(t,(dist.get(t)||0)+1);
 }
 rec(0);
 return {k,M:T.length,N:Q.length,dist:[...dist].map(([a,b])=>a.split(",").map(Number).concat(b))};
}

const B=bank(8), Q=1300, L=1800, DD=65536, S=1n<<72n,D=BigInt(DD), LN=BigInt(L);
const XS=[],YS=[];for(let i=1;i<=12;i++)XS.push(Math.round(i*.00015*DD));for(let i=1;i<=12;i++)YS.push(Math.round(i*.0003*DD));for(let i=0;i<=30;i++)XS.push(Math.round(i*.002*DD));for(let i=1;i<=28;i++)XS.push(Math.round((.06+i*.005)*DD));for(let i=1;i<=60;i++)XS.push(Math.round((.2+i*.02)*DD));
for(let i=0;i<=40;i++)YS.push(Math.round(i*.004*DD));for(let i=1;i<=45;i++)YS.push(Math.round((.16+i*.01)*DD));for(let i=1;i<=45;i++)YS.push(Math.round((.61+i*.045)*DD));
const count=B.dist.reduce((s,z)=>s+z[2],0), N=BigInt(count), xs=XS.length, ys=YS.length;
if(count!==40320||B.dist.length!==87||B.M!==56||B.N!==70)throw Error("block census");
// Floating heuristic only selects a legal tilt; all comparisons thereafter are integer comparisons.
const U=XS.map(()=>new Float64Array(Q+1)), UI=XS.map(()=>new Uint16Array(Q+1));
for(let x=0;x<xs;x++){
 let L0=U[x], A=UI[x];L0.fill(-Infinity);
 for(let y=0;y<ys;y++){
  const a=XS[x]/DD,b=YS[y]/DD;
  let q=-Infinity;for(const [i,j,f] of B.dist)q=Math.max(q,a*i+b*j);
  let z=0;for(const [i,j,f] of B.dist)z+=f*Math.exp(a*i+b*j-q);
  const w=q+Math.log(z/count),sl=b*B.N/Q;
  for(let j=0;j<=Q;j++){const p=j*sl-w;if(p>L0[j]){L0[j]=p;A[j]=y;}}
 }
}
const scores=Array.from({length:Q+1},()=>new Float64Array(Q+1)), ix=Array.from({length:Q+1},()=>new Uint16Array(Q+1));
for(const a of scores)a.fill(-Infinity);
for(let x=0;x<xs;x++)for(let i=0;i<=Q;i++){
 const v=XS[x]*B.M*i/(DD*Q),r=U[x],a=scores[i],id=ix[i];for(let j=0;j<=Q;j++){const z=v+r[j];if(z>a[j]){a[j]=z;id[j]=x;}}
}
function ceil(a,b){if(a<0n){let z=a/b;return z;}return (a+b-1n)/b;}
function lnLow(z){ // -log(z/S) for 1/2 <= z/S <= 1
 const w=S*(S-z)/(S+z),w2=w*w/S;let q=w, v=0n;
 for(let i=1n;i<=39n;i+=2n){v+=q/i;q=q*w2/S;}
 return 2n*v;
}
const log2=lnLow(S/2n), init=ceil(S*D,D+1n), powers=[init];for(let i=0;i<25;i++)powers.push(ceil(powers[i]*powers[i],S));
function expneg(e){let z=S,k=0;while(e){if(e&1)z=ceil(z*powers[k],S);e>>=1;k++;}return z;}
const cache=new Map();
function logmgf(xi,yi){
 const key=xi*ys+yi;if(cache.has(key))return cache.get(key);
 const a=XS[xi],b=YS[yi];let mx=-1e9;for(const [i,j,f] of B.dist)mx=Math.max(mx,a*i+b*j);
 let z=0n;for(const [i,j,f] of B.dist)z+=BigInt(f)*expneg(mx-a*i-b*j);
 let v=ceil(z,N),adj=0n;while(2n*v<S){v*=2n;adj+=log2;}
 const U=ceil(S*BigInt(mx),D)-adj-lnLow(v);cache.set(key,U);return U;
}
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const K=12,P=1n<<17n, PB=2000n*LN;let pd=1n;
for(let j=2;j<=K;j++)pd=lcm(pd,BigInt((2*j)*(2*j-1)));
const pow=Array.from({length:K+1},(_,i)=>P**BigInt(i));
const coef=Array.from({length:K+1},(_,i)=>i<2?0n:pd/BigInt(2*i*(2*i-1)));
function freeUpper(i){
 const b=1871n*BigInt(i+1)-1000n*LN;if(b<=0n)return 0n;
 function evalP(x,m){let z=0n;
  for(let j=m;j>=0;j--)z=z*x+(m===K?coef[j]:coef[j+1]*BigInt(j+1))*pow[m-j];
  return z;
 }
 let lo=0n,hi=P;
 while(hi-lo>1n){const mid=(hi+lo)>>1n;if(b*pd*pow[K-1]>=PB*evalP(mid,K-1))lo=mid;else hi=mid;}
 const val=b*hi*pd*pow[K-1]-PB*evalP(lo,K);
 return ceil(S*val,PB*pd*pow[K]);
}
const L2=LN*LN,L3=L2*LN,L4=L3*LN,L6=L3*L3, CQ=BigInt(Q);
let checked=0,impossible=0,min=null,arg;
for(let i=960;i<L;i++){
  const I=BigInt(i),I2=I*I,I3=I2*I,I4=I2*I2,J3=(I+1n)**3n;
  const f=freeUpper(i), den=L2-I2;
  for(let j=0;j<L;j++){
   const T=BigInt(j),x=I3-(T+1n)*L2,y=T*L2-J3,dt=x>0n?x:y>0n?y:0n;
   const rn=L4*den +3n*(I4*den + dt*dt),rd=4n*L4*den; if(rn>rd){impossible++;continue;}
   const ti=Math.floor(j*Q/L),ri=Number(rn*CQ/rd),xi=ix[ti][ri],yi=UI[xi][ri];
   const V=S*BigInt(XS[xi]*B.M)*T/(D*LN)+S*BigInt(YS[yi]*B.N)*rn/(D*rd)-logmgf(xi,yi)-8n*f;
   if(min===null||min>V){min=V;arg=[i,j,xi,yi];}
   if(V<=0n)throw Error(["bad",i,j,xi,yi,Number(V)/Number(S)/8]);
   checked++;
  }
}
if(checked!==1156307||impossible!==355693||min*1000000n<56n*S)throw Error('certified tally or margin');
console.log({checked,impossible,tilts:cache.size,min:Number(min)/Number(S)/8,arg});
