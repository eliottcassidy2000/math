'use strict';
const eq=(a,b)=>{if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));};
const range=n=>Array.from({length:n},(_,i)=>i), mod=(a,n)=>((a%n)+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function factor(n){const f=[];for(let p=2;p*p<=n;p++){if(n%p)continue;let i=0;for(;n%p===0;n/=p)i++;f.push([p,i]);}if(n>1)f.push([n,1]);return f;}
function t(n){let a=1;while(n%2===0){a*=2;n/=2;}return a;}
function g(n){return factor(n).reduce((a,[p])=>a*t(p-1),1);}
function E(n){return factor(n).reduce((a,[p,e])=>a*(1+e*t(p-1)),1);}
function nu(n){const a=factor(n);return a.some(([_,e])=>e>1)?0:(-1)**a.length;}
function D(n){return range(n).map(i=>i+1).filter(j=>n%j===0);}
function pow(x,e,n){let y=1;for(;e;e=Math.floor(e/2),x=x*x%n)if(e%2)y=y*x%n;return y;}
const units=n=>range(n).filter(i=>gcd(i,n)===1);
const sum=a=>a.reduce((x,y)=>x+y,0);
for(let N of [3,5,7,9,15,21,25,45,161]){
 const U=units(N), H=U.filter(u=>pow(u,U.length/g(N),N)===1);
 eq(U.length/H.length,g(N));
 let C=new Set;for(let d=1;d<N;d++)C.add(Math.min(...H.map(u=>u*d%N)));
 eq(C.size+1,E(N));eq(sum(D(N).map(d=>nu(d)*E(N/d))),g(N));
 if(N<=25){
  let count=0,min=N;
  for(let x=0;x<2**((N-1)/2);x++){
   const s=range(N).map(i=>i===0?0:i<=(N-1)/2?(x>>(i-1)&1):1-(x>>(N-i-1)&1));
   const K=U.filter(u=>s.every((z,d)=>s[u*d%N]===z)).length;
   const q=U.length/K;
   min=Math.min(min,q);if(q===g(N))count++;
  }
  eq(min,g(N));eq(count,2**((E(N)-1)/2));
 }
}
function logMap(p){
 for(let g=2;g<p;g++){let v=1,A=[];for(let j=0;j<p-1;j++){A[v]=j;v=v*g%p;}if(A.filter(x=>x!==undefined).length===p-1)return A;}
 return [undefined,0];
}
for(const [p,e] of [[3,4],[5,3],[7,3],[13,2]]){
 const n=p**e,R=range(n),T=t(p-1),h=(p-1)/T,L=logMap(p),z=e*T;
 function label(x){if(!x)return z;let a=0;for(;x%p===0;x/=p)a++;return a*T+L[x%p]%T;}
 const C=range(z).map(i=>range(p).slice(1).filter(u=>L[u]%T===i%T));
 const sizes=range(z+1).map(a=>a===z?1:h*p**(e-1-Math.floor(a/T)));
 const plus=range(z+1).map(()=>range(z+1).map(()=>new Int32Array(z+1)));
 const B=R.map(label);
 for(let x of R)for(let y of R){
  let a=B[x],b=B[y];plus[a][b][B[(x+y)%n]]++;
  if(a!==z&&b!==z){const A=Math.floor(a/T)+Math.floor(b/T);eq(B[x*y%n],A>=e?z:A*T+(a+b)%T);}
  else eq(B[x*y%n],z);
 }
 for(let a=0;a<=z;a++)for(let b=0;b<=z;b++){
  const out=new Int32Array(z+1);
  if(a===z||b===z)out[Math.min(a,b)]=sizes[a]*sizes[b];
  else{
   const A=Math.floor(a/T),S=Math.floor(b/T);
   if(A!==S)out[Math.min(a,b)]=sizes[a]*sizes[b];
   else{
    for(let x of C[a])for(let y of C[b])if((x+y)%p)out[A*T+L[(x+y)%p]%T]+=p**(2*(e-A-1));
    if((b-a+T)%T===T/2)for(let k=(A+1)*T;k<=z;k++)out[k]=h*p**(e-A-1)*sizes[k];
   }
  }
  eq(plus[a][b],out);
 }
}
function triples(B,k,l){const N=B**k,T=B**l,S=new Set;for(let a=0;a<N;a++)for(let b=0;b<N;b++)S.add(a%T+T*(b%T+T*(Math.floor(a*b/N)%T)));return S.size;}
eq(triples(10,2,1),999);eq(triples(10,3,1),1000);
for(const T of [2,3,4,5,7,9,10,16,25,27,81]){
 const N=T**3;for(let r=0;r<T;r++)for(let s=0;s<T;s++)for(let j=0;j<T;j++){
  const a=N/T+r-(r+s>T?T:0),b=s+T*j;eq(a%T,r);eq(b%T,s);eq(Math.floor(a*b/N),j);
 }
}
for(let M of [5,7,10,23])for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let s=0;s<M;s++){
 const k=(x,y)=>Math.floor((x+y)/M), q=x=>Math.floor(s*x/M);
 eq(k(a,b)+k((a+b)%M,s),k(b,s)+k(a,(b+s)%M));
 eq(k(s*a%M,s*b%M),s*k(a,b)+q((a+b)%M)-q(a)-q(b));
}

for(const [p,e] of [[3,4],[5,3],[7,3],[13,2],[17,2]]){
 const N=p**e,L=logMap(p),T=t(p-1),K=p**(e-1);
 function sg(a,u){return (L[u]+a)%T<T/2?1:-1;}
 function strip(x){let a=0;while(x&&x%p===0){a++;x/=p;}return [a,x];}
 // Reduce modulo Phi_{p^e}(Z)=1+Z^K+...+Z^{(p-1)K}.
 function reduce(co){const O=co.slice(0,(p-1)*K);
  for(let a=0;a<K;a++)for(let b=0;b<p-1;b++)O[a+b*K]-=co[a+(p-1)*K];
  return O;
 }
 for(let j=0;j<e;j++){
  const R=new Int32Array(N),E=new Int32Array(N);
  for(let x=1;x<N;x++){const [a,u]=strip(x);R[p**j*x%N]+=sg(a,u%p);}
  for(let u=1;u<p;u++)E[K*u]=p**j*sg(e-j-1,u);
  eq(reduce(R),reduce(E));
 }
 if(N<=125){
  const U=units(N), H=U.filter(u=>pow(u,U.length/g(N),N)===1);
  const ids=new Map(),marks=new Map();
  for(let x=0;x<N;x++)for(let y=0;y<N;y++){
   const C=Math.min(...H.map(h=>N*(h*x%N)+h*y%N));
   let m='zero';
   if(x||y){const [a,u]=x?strip(x):[e,0], [b,v]=y?strip(y):[e,0];
    const s=a<=b?u:v,j=Math.max(a,b),w=a<=b?v:u,n=p**(e-j);
    let r=0;if(n>1)while(r*s%n!==w%n)r++;
    m=[a,b,L[s%p]%T,r].join(',');
   }
   if(ids.has(m))eq(ids.get(m),C);if(marks.has(C))eq(marks.get(C),m);ids.set(m,C);marks.set(C,m);
  }
 }
}
console.log('Unit-phase families, additive-order inversion, arithmetic buckets and sharp radix windows passed.');
