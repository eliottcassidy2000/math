const assert=require("node:assert/strict"),emit=x=>console.log(JSON.stringify(x));
const A=35n,B=8n;
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let r=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)r=r*a%m;return r;}
const samples=[];
for(const [p,m] of [[13n,12n],[17n,8n],[43n,2n]]){
 const v=x=>mod(x,p);
 let t=1n,order=0n,q=v(A*pow(B,p-2n,p));
 do{t=v(t*q);order++;}while(t!==1n);
 if(order!==m||(A**m-B**m)%p**2n===0n)throw Error("order or valuation");
 for(const k of [2n,3n]){
   const M=p**k, inv4=pow(4n,p**(k-1n)*(p-1n)-1n,M),g=x=>mod((x*x-29n)*inv4,M);
   const seen=new Set(), sizes={};let example;
   for(let x=0n;x<M;x++)if([-7n,5n,-1n].some(z=>mod(x-z,p)===0n)&&!seen.has(x)){
      let y=x,a=[];do{if(seen.has(y))throw Error("not a permutation");seen.add(y);a.push(y);y=g(y);}while(y!==x);
      sizes[a.length]=(sizes[a.length]||0)+1;
      if(k===2n&&a.length===Number(3n*m)&&!example)example=a.map(String);
   }
   samples.push([String(p),String(k),sizes,example]);
 }
}
emit(samples);
assert.deepEqual(samples.map(z=>z[2]),[{3:1,36:1},{3:1,36:1,468:1},{3:1,24:2},{3:1,24:2,408:2},{3:1,6:21},{3:1,6:21,258:21}]);
function val3(t){if(t===0n)return Infinity;let n=0;while(t%3n===0n){t/=3n;n++;}return n;}
for(const rs of [[-7,5,-1],[5,-1,-7],[-1,-7,5]]){
 let P=[0n,1n],D=1n;
 for(const r of rs){const Q=Array(2*P.length-1).fill(0n);for(let i=0;i<P.length;i++){Q[i]+=2n*BigInt(r)*D*P[i];for(let j=0;j<P.length;j++)Q[i+j]+=P[i]*P[j];}P=Q;D=4n*D*D;}
 P[1]-=D;
 assert.equal(val3(P[1]),3);
 for(let i=2;i<=4;i++)assert.ok(val3(P[i])>=[0,0,3,1,1][i]);
}
let coeff=[1n],mass=1n;
for(let j=1;j<=7;j++){
 const v=420/j;mass*=BigInt(1+v);
 const b=Array(coeff.length+v).fill(0n);
 for(let a=0;a<coeff.length;a++)for(let t=0;t<=v;t++)b[a+t]+=coeff[a];
 coeff=b;
}
assert.equal(coeff.length-1,1089);
assert.equal(coeff.reduce((s,c)=>s+c,0n),mass);
assert.equal(2n*coeff.reduce((s,c,i)=>s+BigInt(i)*c,0n),1089n*mass);
console.log("Finite tube checks, ternary resonance, and exact cost inventory OK");
