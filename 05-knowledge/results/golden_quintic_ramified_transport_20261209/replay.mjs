// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);};
const eq=(a,b)=>String(a)===String(b);
function ring(l,f){
 l=BigInt(l);f=f.map(BigInt);const d=f.length+1,rel=Array(d+1).fill(0n);
 for(let i=0;i<f.length;i++){rel[i]-=2n*f[i];rel[i+1]+=f[i];}rel[d-1]-=2n; // leading term of f*(x-2)
 const red=a=>{a=[...a];while(a.length<d)a.push(0n);for(let i=a.length-1;i>=d;i--)for(let j=0;j<d;j++)a[i-d+j]-=a[i]*rel[j];return a.slice(0,d);};
 const D=red([1n]),Z=red([0n]),X=red([0n,1n]),F=[...f,1n];
 // The degree is deg(f)+1, so f is itself in the reduced basis.
 const add=(a,b)=>a.map((x,i)=>x+b[i]),neg=a=>a.map(x=>-x);
 const mul=(a,b)=>{const c=Array(2*d-1).fill(0n);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];return red(c);};
 const Id=[D,Z,Z,D],J=[D,neg(D),D,neg(D)],A=[X,neg(D),D,Z];
 const reduce=(a,m)=>a.map(v=>v.map(x=>((x%m)+m)%m));
 function mp(a,b,m){return reduce([add(mul(a[0],b[0]),mul(a[1],b[2])),add(mul(a[0],b[1]),mul(a[1],b[3])),add(mul(a[2],b[0]),mul(a[3],b[2])),add(mul(a[2],b[1]),mul(a[3],b[3]))],m);}
 function pow(n,m){let p=A,t=Id;for(;n;n>>=1n,p=mp(p,p,m))if(n&1n)t=mp(t,p,m);return t;}
 const nc=J.map((j,i)=>add(Id[i],mul(F,j)));
 ck(eq(pow(l,101n),reduce(nc,101n)),"exact conductor lap");
 for(let k=1n;k<=6n;k++){
  const m=l**k;
  ck(!eq(pow(m,m),Id)&&eq(pow(l*m,m),Id),"extra digit");
  const R=pow(m,m);
  for(let i=0;i<4;i++){
   const delta=add(R[i],neg(Id[i]));
   ck(delta.reduce((v,x,j)=>v+x*2n**BigInt(j),0n)%m===0n,"rational branch");
   const lead=delta.at(-1);
   ck(delta.slice(0,-1).every((v,j)=>(v-lead*f[j])%m===0n),"polygon branch");
  }
 }
 const modp=1009n;
 const rpoly=(a,b)=>a.reduceRight((z,t)=>add(mul(z,b),red([t])),Z);
 function Ap(n){
   const O=pow(BigInt(n),modp), dn=add(O[0],O[3]);
   return [dn,[D,add(O[0],neg(dn)),Z,O[2]]];
 }
 for(const n of [2,3,5,7,11])for(const m of [2,3,5,7,11]){
   const [dn,Pn]=Ap(n),[,Pm]=Ap(m),[,Pnm]=Ap(n*m);
   const got=mp(Pn,Pm.map(q=>rpoly(q,dn)),modp);
   ck(eq(reduce(Pnm,modp),got),"marked comparison cocycle");
   ck(eq(mp(pow(BigInt(n),modp),Pn,modp),mp(Pn,[dn,neg(D),D,Z],modp)),"intertwiner");
 }

}
ring(5,[-1,1]);ring(7,[-1,-2,1]);ring(11,[1,3,-3,-4,1]);
function v5(x){if(!x)return Infinity;let n=0;while(x%5n===0n){n++;x/=5n;}return n;}
const D=x=>x**5n-5n*x**3n+5n*x;
for(const e of [-2n,2n])for(let a=-35n;a<=35n;a++)for(let b=-35n;b<=35n;b++)if(a!==b){
 let x=e+5n*a,y=e+5n*b;const s=v5(x-y);
 for(let i=1;i<=3;i++){x=D(x);y=D(y);ck(v5(x-y)===s+2*i,"trace valuation");if(i===2)break;}
}
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const scale=(a,k)=>a.map(x=>k*x);
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function D5(a){const b=mul(a,a),c=mul(a,b);return add(add(mul(b,c),scale(c,-5n)),scale(a,5n));}
let p=[-2n,1n];for(let r=1;r<=4;r++){p=D5(p);const f=add(p,[-3n]);ck(f[0]===-5n&&f.at(-1)===1n&&f.slice(1,-1).every(x=>x%5n===0n),"Eisenstein depth");}
console.log("conductor kernels, divided trace valuation, inverse Eisenstein tower passed");
