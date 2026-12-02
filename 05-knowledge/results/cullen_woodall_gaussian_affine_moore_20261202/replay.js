"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const mod=(a,p)=>(a%p+p)%p;
const pow=(a,b,p)=>{let r=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)r=r*a%p;return r;};
const isPrime=n=>{if(n<2n)return false;for(let k=2n;k*k<=n;k++)if(n%k===0n)return false;return true;};
const sq=(a,p)=>{a=mod(a,p);return a===0n?0:Number(pow(a,(p-1n)/2n,p)===1n?1:-1);};
function cert(N,X,t){
 const d=mod(1n+t*t,N), inv=(()=>{let a=N,b=d,u=0n,v=1n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return a===1n?mod(u,N):null;})();
 if(inv===null)return false;
 const mul=([a,b],[c,d])=>[mod(a*c-b*d,N),mod(a*d+b*c,N)];
 let z=[mod((1n-t*t)*inv,N),mod(2n*t*inv,N)],r=[1n,0n];
 for(let j=X/2n;j;j>>=1n,z=mul(z,z))if(j&1n)r=mul(r,z);
 return r[0]===N-1n&&r[1]===0n;
}
const tried=[];
for(let n=2n;n<=9n;n++){
 const X=n*(1n<<n);
 for(const N of [X-1n,X+1n]){
  const p=isPrime(N); let yes=0n;
  for(let t=0n;t<N;t++){
   const c=cert(N,X,t);
   if(p)assert(c===(sq(1n+t*t,N)===-1),"prime sign identity");
   if(c)yes++;
  }
  assert(yes===(p?X/2n:0n),"prime seed count");
  tried.push([String(N),String(yes)]);
 }
}
const good=(p)=>Array.from({length:Number(p)},(_,i)=>BigInt(i)).filter(y=>sq(y+1n,p)===-1&&sq(y-1n,p)===-1).map(Number);
assert(good(5n).length===0&&good(17n).join()==="4,6,11,13","small common seed phases");
function orbits(H){
 const done=new Set(),out=[];
 for(let a=1;a<=6;a++)if(!done.has(a)){
  const s=[...new Set(H.map(h=>a*h%7))];s.forEach(x=>done.add(x));out.push(s);
 }
 return out;
}
const floors=[];
for(const H of [[1],[1,6],[1,2,4],[1,2,3,4,5,6]]){
 const o=orbits(H),def=o.reduce((a,s)=>{const r=(8*57*s.length)%15;return a+r*(15-r);},0);
 floors.push([o,def,Math.ceil(def*56**2/(14*109))]);
}
assert(floors.map(r=>r[2]).join()==="666,222,148,111","affine floors");
console.log(JSON.stringify({tried,phases:good(17n),floors}));
