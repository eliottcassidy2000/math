'use strict';
const B=j=>1n<<BigInt(j);
function F(u){let f=0n;for(;u;u>>=1n)if(!(u&1n))f+=(u>>1n)+(u>>1n&1n);return f;}
const P=u=>37n+71n*u+23n*(F(u)+(u&1n));
function rev(y,j){let z=0n;for(;j--;y>>=1n)z=2n*z+(y&1n);return z;}
const U=(x,y,j,c=12n)=>(16n*x+c+1n)*B(j)-1n-rev(y,j);
const box=(x,y,j)=>[12n,5n,10n,3n].map(c=>P(U(x,y,j,c)));
const check=(b,m)=>{if(!b)throw Error(m);};
const mod=(x,n)=>(x%n+n)%n;
const sq=new Set(Array.from({length:11},(_,i)=>BigInt(i+1)**2n%23n));
function spend(R) {
 check(R%2n===0n,'even residual');
 const rem=mod(R,23n),t=rem===0n?26:sq.has(rem)?2:6;
 for(let j=t+2;;j++){
  const V=(15n*B(t+1)+3n)*B(j-t-1);
  if((71n*V-R)%23n)continue;
  for(let k=0n;k<42n;k++){
   const y=(2n*k+1n)*B(t);
   if(y>=B(j-1))continue;
   const C=(30n*B(t)+3n)*k+(k&1n)+15n*B(t)-30n+(71n*V-R)/23n;
   const p=mod(C,126n)===0n?0n:mod(C,126n)===64n?1n:-1n;
   if(C<0n||p<0n)continue;
   const w=(C-p)/63n,x=4n*w+1n;
   const old=box(x,y,j),now=box(x+1n,y-1n,j);
   check(now.every((v,i)=>v-old[i]===R),'shift of all corners');
   return {R,j,t,k,w,x,y,h:old[0],A:old[1]-old[0],G:old[2]-old[0],u:U(x,y,j),v:U(x+1n,y-1n,j)};
  }
 }
}

const r=[126,28,80,20,64,30,42],Q=33;
const flip=r=>{let s=r.slice();s[3]^=1<<6;s[6]^=1<<3;return s;};
function dp(R,cycle=false){
 const n=R.length,m=1<<n,a=n-1,E=new Int32Array(m*n),h=new Int32Array(m);h[0]=1;
 if(cycle)E[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(E[s*n+i]){
  h[s]+=E[s*n+i];
  for(let v=R[i]&~s;v;v&=v-1){const j=31-Math.clz32(v&-v);E[(s|1<<j)*n+j]+=E[s*n+i];}
 }
 return {h,E,H:h[m-1],cycles:R.reduce((z,x,i)=>z+(x>>a&1)*E[(m-1)*n+i],0)};
}
function core(R){
 const {h,E}=dp(R),m=1<<R.length;
 let l=0,o=0,c=0;
 for(let s=1;s<m;s++)for(let i=0;i<R.length;i++)if(Q&s&(1<<i)){
  const z=E[s*R.length+i]*h[(m-1)^s];l+=z;
  if(s.toString(2).replace(/0/g,'').length%2)o+=z;
  if(s===m-1)c+=E[s*R.length+i];
 }
 return [dp(padded(R,0)).H,h[m-1],l,o,c];
}
function padded(R,U){
 const b=U===0?[]:[...U.toString(2)].map(Number),k=b.length,n=k+R.length,a=n;
 const S=Array(n+1).fill(0);
 for(let i=0;i<k;i++){
  for(let j=i+1;j<n;j++)S[i]|=1<<j;
  if(b[i])S[a]|=1<<i;else S[i]|=1<<a;
 }
 for(let i=0;i<R.length;i++){
  S[k+i]=R[i]<<k;
  if(Q>>i&1)S[k+i]|=1<<a;else S[a]|=1<<(k+i);
 }
 return S;
}
check(core(r).join(',')==='37,23,71,47,1'&&core(flip(r)).join(',')==='39,23,71,47,1','cut signatures');

for(let j=1;j<=7;j++)for(let x=1n;x<=20n;x++)for(let y=0n;y<B(j);y++){
 const [h,a,b,c]=box(x,y,j);
 check(a-h===-497n*B(j)-161n*(x+y)-184n+23n*((x&1n)+(y&1n)),'outer guard');
 check(b-h===-142n*B(j)-46n*(x+y+1n),'inner guard');
 check(c+h===a+b,'independent gains');
}
for(const [x,y,j] of [[1n,2n,2],[2n,1n,2],[7n,1n,2],[5n,3n,2]]){
 for(const D of [12n,5n,10n,3n])for(const f of [0,1]){
  const u=U(x,y,j,D),R=padded(f?flip(r):r,Number(u));
  check(BigInt(dp(R).H)===P(u)+BigInt(2*f),'direct physical count');
  check(dp(R,true).cycles===1,'unique spanning directed cycle');
 }
}
for(let r=-1024n;r<=1024n;r+=2n){
 const d=spend(r);let z=d.u^d.v,n=0;
 while(z){n++;z&=z-1n;}
 check(n===d.t+3&&n<=29&&d.u.toString(2).length===d.v.toString(2).length,'same physical vertices and bounded arc edit');
}
for(const r of [2n,4672n,-58n,46n]){
 console.log(JSON.stringify(spend(r),(_,v)=>typeof v==='bigint'?v.toString():v));
}
console.log('Exact guard formulae, 32 direct tournament counts and cycles, and 1025 signed residuals checked.');
