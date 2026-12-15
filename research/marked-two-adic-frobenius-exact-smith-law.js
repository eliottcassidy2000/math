'use strict';
console.log(JSON.stringify((()=>{
const assert=(x,s)=>{if(!x)throw Error(s)};
const mod=(a,m)=>(a%m+m)%m;
const v=(x)=>x===0?Infinity:Math.log2(Math.abs(x)&-Math.abs(x));
const inv=(a,m)=>{let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return mod(x,m)};
let matrixCases=0, tailChecks=0;
for(let n=3;n<=6;n++){
 const M=2**n;
 for(let r=1;r<=Math.min(n,3);r++)for(let s=1;s<=r;s++)for(let p=1;p<M;p+=2){
  if(v(p-1)<s)continue;
  const t=v(p-1), cnt=Array(n+1).fill(0), tails=Array.from({length:n},()=>Array(n+1).fill(0));let N=0;
  for(let a=1;a<M;a+=2**r)for(let c=0;c<M;c+=2**r)for(let b=0;b<M;b+=2**s){
    let d=mod((p+b*c)*inv(a,M),M),k=Math.min(n,v(a-1),v(b),v(c),v(d-1));cnt[k]++;N++;matrixCases++;
    if(k<n){const det=(a-1)*(d-1)-b*c;for(let j=k;j<=n;j++)if(det%2**(j+k)===0)tails[k][j]++}
  }
  const mass=k=>k<=s?1:k>t?0:2**(-(k-s)-2*Math.max(0,k-r));
  for(let k=0;k<n;k++){
   assert(cnt[k]===N*(mass(k)-mass(k+1)),"mass");
   if(cnt[k])for(let j=k+1;j<=n;j++){
    let tail=k<r?2**(-(j-r>0?j-r:0)):(k===t?3/4:3/7)*2**(-(j-k-1));
    assert(Math.abs(tails[k][j]-cnt[k]*tail)<1e-8,JSON.stringify({n,r,s,p,k,j,observed:tails[k][j],expected:cnt[k]*tail})); tailChecks++;
   }
  }
  assert(cnt[n]===N*mass(n),"last mass");
 }
}
const A=-15745932530829089880n,B=24028219957095969426339278400n;
const primes=[];for(let p=3;p<400;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const groups=[];
for(const p of primes){
 const a=Number((A%BigInt(p)+BigInt(p))%BigInt(p)),b=Number(B%BigInt(p)),u=inv(4,p);
 // Monic equation Y² = x³ + ux² + ax + b.
 const discr=mod(u*u*a*a-4*a*a*a-4*u*u*u*b-27*b*b+18*u*a*b,p);
 if(!discr)continue;
 const sq=Array.from({length:p},()=>[]);for(let y=0;y<p;y++)sq[y*y%p].push(y);
 const pts=[];for(let x=0;x<p;x++)for(const y of sq[mod(x*x*x+u*x*x+a*x+b,p)])pts.push([x,y]);
 const add=(P,Q)=>{if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,w]=Q;if(x===z&&mod(y+w,p)===0)return null;
  const l=x===z?mod((3*x*x+2*u*x+a)*inv(mod(2*y,p),p),p):mod((w-y)*inv(mod(z-x,p),p),p);
  const r=mod(l*l-u-x-z,p);return [r,mod(l*(x-r)-y,p)]};
 const mul=(n,P)=>{let R=null;while(n){if(n%2)R=add(R,P);P=add(P,P);n=Math.floor(n/2)}return R};
 const N=pts.length+1,S=v(N);let j=0;
 for(const P of pts){let Q=mul(N/2**S,P),k=0;while(Q){Q=add(Q,Q); k++;assert(k<=S,"group");}j=Math.max(j,k)}
 const e=S-j;assert(e>=1&&j>=3&&e<=v(p-1),"marks");
 if(p%8===1&&S>=5)groups.push([p,N,e,j]);
}
return {matrixCases,tailChecks,groups};
})(),null,2));
