"use strict";
const assert=require('node:assert/strict');
function add(a,b,k=1){for(let j=0;j<b.length;j++)a[j]=(a[j]||0)+k*b[j];}
function pop(i){let n=0; for(;i;i&=i-1)n++; return n;}
function model(x,y,lower){
 const left=x?x.toString(2):'', right=y?y.toString(2).split('').reverse().map(b=>b==='1'?'0':'1').join(''):'';
 const tags=left+'110001'+right, n=tags.length, all=(1<<(n+1))-1;
 const d=[16,5,9,19,38,15];
 if(lower){d[1]^=1<<4; d[4]^=1<<1;}
 const rows=new Array(n+1).fill(0), o=left.length;
 for(let i=0;i<n;i++){
   if(tags[i]==='1') rows[n]|=1<<i; else rows[i]|=1<<n;
   for(let j=i+1;j<n;j++){
     if(i<o||j>=o+6||(d[i-o]>>(j-o)&1))rows[i]|=1<<j;
     else rows[j]|=1<<i;
   }
 }
 const paths=(mask,starts,ends)=>{
   if(!mask)return 1;
   function rec(rem,v){
     if(!rem)return +(!!(ends&(1<<v)));
     let k=0;
     for(let b=rem&rows[v];b;b&=b-1){
       const bit=b&-b;
       k+=rec(rem^bit,31-Math.clz32(bit));
     }
     return k;
   }
   let k=0;
   for(let b=mask&starts;b;b&=b-1){
     const bit=b&-b;k+=rec(mask^bit,31-Math.clz32(bit));
   }
   return k;
 };
 const cache=new Map([[0,[1]]]);
 function packs(mask){
   if(cache.has(mask))return cache.get(mask);
   const bit=mask&-mask, rem=mask^bit, v=31-Math.clz32(bit);
   let predecessors=0;
   for(let i=0;i<=n;i++)if(rows[i]&bit)predecessors|=1<<i;
   const out=packs(rem).slice();
   for(let s=rem;s;s=(s-1)&rem){
     const z=pop(s);
     if(z<2 || z%2)continue;
     const c=paths(s,rows[v],predecessors);
     if(c)add(out,[0,...packs(rem^s)],c);
   }
   cache.set(mask,out);
   return out;
 }
 return {all,tag:rows[n],paths,packs};
}
function f(n){
 let s=0n,p=0n;
 for(const b of n.toString(2)){
   if(b==='0')s+=p+p%2n;
   p=2n*p+BigInt(b);
 }
 return s;
}
for(const lower of [true,false]){
 const {all,tag,paths,packs}=model(0,0,lower);
 const U=[],V=[],W=[];
 for(let s=0;s<64;s++){
   const p=packs(63^s);
   if(s){
     add(U,p,paths(s,63,63^tag));
     add(V,p,paths(s,tag,63));
   }
   add(W,p,paths(s,63,63));
 }
 assert.deepEqual([packs(63),packs(all),U,V,W],lower?
 [[1,12,1],[1,45,5],[93,18],[100,31],[188,64,1]]:
 [[1,12,1],[1,42,7],[87,21],[94,34],[188,64,1]]);
 for(const x of [0,2,4,6])for(const y of [0,2,4,6]){
   const t=model(x,y,lower);
   const expect=packs(all).slice();
   add(expect,[0,...packs(63)],Number(f(BigInt(x))+f(BigInt(y)))/2);
   add(expect,[0,...U],x/2); add(expect,[0,...V],y/2); add(expect,[0,...W],x*y/2);
   while(expect.at(-1)===0)expect.pop();
   assert.deepEqual(t.packs(t.all),expect);
 }
}
function height(x,y){return 111n+129n*x+162n*y+320n*x*y+29n*(f(x)+f(y));}
const mod=(v,m)=>(v%m+m)%m;
for(const [x,y,r] of [[4n,28n,-49n],[52n,2n,-82n]]){
 assert.equal(height(x,y),41757n);
 assert.equal(-1n-3n*(x+y)/2n,r);
}
const local=(a,m,r)=>mod(m*m+m+28n-(2n*a-m+2n)**2n-r,29n)===0n;
const slots=Array.from({length:29},(_,i)=>BigInt(i));
const sq=new Set(slots.map(a=>a*a%29n));
for(const m0 of slots){
 const m=m0%2n?m0:m0+29n;
 let n=0;
 for(const r of slots){
   const hit=slots.some(a=>local(a,m,r));
   assert.equal(hit,sq.has(mod(m*m+m+28n-r,29n)));
   if(hit)n++;
   for(const a of slots)assert.equal(local(a,m,r),mod(height(2n*a,2n*(m-a+29n))-r,29n)===0n);
 }
 assert.equal(n,15);
}
function root(n,k){
 let a=0n,b=1n<<((BigInt(n.toString(2).length)+k-1n)/k);
 while(b-a>1n){let m=(a+b)/2n;if(m**k<=n)a=m;else b=m;}return a;
}
function select(h,M,b0,r){
 const N=root(h**3n,2n), X=1n<<BigInt(N.toString(2).length-1);
 const D=1n << (BigInt(N.toString(2).length-1)/6n-39n);
 const joint=M%29n===0n?M:M*29n;
 let j=mod(b0,M);
 if(M%29n!==0n)while(mod(24n+5n*j-r,29n)!==0n)j+=M;
 const a0=slots.find(a=>local(a,j,r));
 if(a0===undefined)return null;
 let phase=D-1n;
 while(phase%joint!==j)phase+=D;
 const step=joint*D, A=2560n,B=603n,C=735n;
 const P=4n*(A*(2n*N-280n)+B*C);
 const peak=m=>(A*m+B+C)**2n>=P;
 const m0=(root(P,2n)-B-C)/A;
 let m=m0+mod(phase-m0,step);
 if(!peak(m))m+=step;
 assert(peak(m)&&!peak(m-step)); m+=step;
 const W=root(step*(root(X,2n)+1n),2n)+1n, mid=(A*m+B-C)/(2n*A);
 let hi=(mid-a0)/29n,lo=(mid-W-a0)/29n;
 const read=i=>{const a=29n*i+a0; assert(a>0n&&m>a);return height(2n*a,2n*(m-a));};
 assert(read(lo)<=N&&read(hi)>N);
 while(hi-lo>1n){const j=(lo+hi)/2n;if(read(j)>N)hi=j;else lo=j;}
 const L=read(hi);
 assert.equal(mod(m-b0,M),0n);
 assert.equal(mod(L-r,29n),0n);
 assert(L**2n>h**3n);
 return {L,fits:(L+3n)**2n<(h+1n)**3n};
}
let count=0;
for(const e of [448n,480n,512n,576n]){
 const h=2n**e+123456789012345678901n;
 for(const [M,b,r] of [[11n,7n,28n],[29n,7n,26n],[87n,74n,10n],[101n,42n,4n]]){
   const ans=select(h,M,b,r);
   if(ans===null)continue;
   assert(ans.fits); count++;
 }
 assert.equal(select(h,29n,0n,26n),null); // discriminant 2 is nonsquare mod 29
}
assert(count>=8);
console.log({fullHosts:32,residuePairs:841,strictCriticalShells:count});
