'use strict';
function count(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;for(let m=1;m<M;m++)for(let i=0;i<n;i++){const c=E[m*n+i];if(!c)continue;
 if(m===M-1)h+=c;
 for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
 }return h;
}
function board(n,code){const rows=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>=1)if(code&1)rows[i]|=1<<j;else rows[j]|=1<<i;return rows;}

function profile(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n),I=new Int32Array(M*n),h=new Int32Array(M);
 h[0]=1;
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=I[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){
  const c=E[m*n+i],d=I[m*n+i];h[m]+=c;
  if(c)for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
  if(d)for(let f=(M-1)&~(R[i]|m);f;f&=f-1){const j=31-Math.clz32(f&-f);I[(m|1<<j)*n+j]+=d;}
 }
 const L=Array(n).fill(0),O=L.slice(),K=L.slice(),A=Array.from({length:n},()=>L.slice());
 for(let m=0;m<M;m++){
  const s=M-1-m,odd=m.toString(2).replace(/0/g,'').length%2;
  for(let i=0;i<n;i++){
   const c=E[m*n+i];if(!m)K[i]=I[s*n+i];if(!c)continue;
   L[i]+=c*h[s];if(odd)O[i]+=c*h[s];
   if(!s)continue;
   for(let j=0;j<n;j++)A[i][j]+=c*I[s*n+j];
  }
 }
 return q=>{
  let H=0,l=0,o=0;
  for(let i=0;i<n;i++){
   if(q>>i&1){l+=L[i];o+=O[i];H+=E[(M-1)*n+i];for(let j=0;j<n;j++)if(!(q>>j&1))H+=A[i][j];}
   else H+=K[i];
  }
  return [h[M-1],l,H+2*o-l,H,2*o-l];
 };
}

const chk=(x,m)=>{if(!x)throw Error(m);};
function F(u){let ans=0;while(u){const v=u>>1;if(!(u&1))ans+=v+(v&1);u=v;}return ans;}
const P=u=>37+27*u+11*F(u)+(u&1);
const low=[24,1,3,6,14], high=[92,117,24,82,32,13,52];
function pad(R,Q,U){
 const b=U?[...U.toString(2)].map(Number):[], k=b.length,n=k+R.length,A=Array(n+1).fill(0);
 for(let i=0;i<k;i++){
  for(let j=i+1;j<n;j++)A[i]|=1<<j;
  if(b[i])A[n]|=1<<i;else A[i]|=1<<n;
 }
 for(let i=0;i<R.length;i++){
  A[k+i]=R[i]<<k;
  if(Q>>i&1)A[k+i]|=1<<n;else A[n]|=1<<(k+i);
 }
 return A;
}
for(const [h,r] of [[49,[108,117,64,22,69,92,8]],[63,pad([],0,76)],[343,[44,97,210,70,75,28,33,123]]])chk(count(r)===h,'exceptional atom witness');
for(let n=1;n<=6;n++)for(let b=0;b<2**(n*(n-1)/2);b++){
 const h=count(board(n,b));chk(h!==7&&h!==21,'forbidden small order');
}
chk(profile(low)(2).join(',')==='11,27,38,37,1','first cut profile');
chk(profile(high)(4).join(',')==='77,189,266,259,7','second cut profile');
for(let u=0;u<=40;u++)chk(count(pad(low,2,u))===P(u)&&count(pad(high,4,u))===7*P(u),'paired physical path counts');
const prime=new Uint8Array(1000001);prime.fill(1,2);
for(let p=2;p*p<prime.length;p++)if(prime[p])for(let q=p*p;q<prime.length;q+=p)prime[q]=0;
const seeds=new Set();
for(let u=0;37+27*u<prime.length;u++){const h=P(u);if(h<prime.length&&prime[h])seeds.add(h);}
chk(seeds.size===4524&&[...seeds].filter(p=>p>80557).length===4040,'prime-atom census');
console.log('Both gaps checked through order six; the three exceptional atoms and 4,524 paired prime atoms certified.');
