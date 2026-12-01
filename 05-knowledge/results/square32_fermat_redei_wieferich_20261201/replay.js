// node replay.js, no packages required.
const check=(x,m="assertion")=>{if(!x)throw Error(m)};
const F=[3n,5n,17n,257n,65537n];
function pow(a,n,m){a=(a%m+m)%m;let x=1n;while(n){if(n&1n)x=x*a%m;n>>=1n;a=a*a%m;}return x}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function chi(a,p){const r=pow(BigInt(a),(BigInt(p)-1n)/2n,BigInt(p));check(r!==0n);return r===1n?0:1}
const getmask=(t,fn)=>Array.from({length:t},(_,i)=>fn(i)<<i).reduce((a,b)=>a|b,0);
const Rp=[0,1,2,3,4].map(i=>getmask(5,j=>i!==j?chi(F[j],F[i]):0));
check(Rp.join()==="30,29,3,3,3");
function ker(m){return Array.from({length:32},(_,i)=>i).filter(v=>Rp.every((r,i)=>{
 let c=v&(r^(m&(1<<i)));let z=0;while(c){z^=1;c&=c-1;}return z===0;
}));}
const hist={};const full=[];
for(let m=0;m<32;m++){const h=ker(m).length;hist[h]=(hist[h]??0)+1;if(h===1)full.push(m)}
check(full.join()==="13,14,21,22,25,26,28");
check([hist[1],hist[2],hist[4],hist[8]].join()==="7,14,9,2");
check(ker(3).join()==="0,3,12,15,20,23,24,27");
check(ker(30).join()==="0,30");
function vec(p){return getmask(5,i=>chi(p,F[i]));}
check(vec(13)===2&&vec(29)===21&&vec(1093)===30);
for(const k of [3,5,17,257,65537,13,29,163,1093,3511])check(prime(k));
const D=F.reduce((a,b)=>a*b,-29n);
check(D===-124554051555n);
const controls=[349,631,1039,1861,2311,2371,2971,3061,3319,4201,4591,4639,5011,5419,5881,6379];
check(controls.every(p=>prime(p)&&[-3,5,17,257,65537,29].every(d=>chi(d,p)===0)));
check(BigInt(controls.at(-1))**2n < -D/4n);

const products=Array.from({length:32},(_,m)=>F.reduce((a,b,i)=>a*((m>>i&1)?b:1n),1n));
function distinct(f){return new Set(products.map(f)).size;}
function quot(a,p){return (pow(a,p-1n,p*p)-1n)/p}
for(const [p,t,w] of [[1093n,364n,487n],[3511n,1755n,51n]]){
 let ord=1n,u=2n%p;while(u!==1n){ord++;u=2n*u%p;}
 check(ord===t&&quot(2n,p)===0n&&(pow(2n,p-1n,p**3n)-1n)/(p*p)===w);
 check(distinct(a=>a%p)===32&&distinct(a=>quot(a,p))===32);
 console.log("Wieferich prime",String(p),"Fermat-quotient vector",F.map(a=>Number(quot(a,p))));
}
const p=163n;
check(F.every(f=>chi(f,p)===1));
check(F.map(f=>Number(quot(f,p))).join()==="65,2,151,139,0");
check(distinct(a=>a%p)===28&&distinct(a=>quot(a,p))===16&&distinct(a=>a%(p*p))===32);
check((pow(65537n,p-1n,p**3n)-1n)/(p*p)===105n);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function forms(D){const f=[];for(let a=1;3*a*a<=-D;a++)for(let b=-a;b<=a;b++){
 if((b*b-D)%(4*a))continue;const c=(b*b-D)/(4*a);
 if(a>c||((Math.abs(b)===a||a===c)&&b<0)||gcd(gcd(a,b),c)!==1)continue;f.push([a,b,c]);}return f}
for(const [d,h,t] of [[-163,1,1],[-652,3,1],[-4372,10,2],[-3511,41,1],[-14044,41,1],[-5460,16,16],[-7392,16,16]]){
 const f=forms(d);check(f.length===h&&f.filter(([a,b,c])=>b===0||b===a||a===c).length===t);
}
const base=[0b001011,0b010001,0b010101,0b100110,0b111001]; // bits 2 through 7
function basis(masks){let b=Array(6).fill(0);for(let x of masks)for(let d=5;d>=0;d--){
  if(x>>d&1){if(b[d])x^=b[d];else{b[d]=x;break}}
 }return b.filter(Boolean);}
let births=[],before=0;
for(let n=1;n<=32;n++){
 const g=Array.from({length:n+1},()=>[]);
 for(let v=1;v<=n;v++)for(let w=v+1;w<=n;w++){
  const k=Math.sqrt(w+v);if(!Number.isInteger(k))continue;
  const e=1<<(k-2);g[v].push([w,e]);g[w].push([v,e]);
 }
 const u=Array(n+1).fill(-1),cycles=[];
 for(let r=1;r<=n;r++)if(u[r]===-1){
  const Q=[r];u[r]=0;for(let j=0;j<Q.length;j++)for(const [w,e] of g[Q[j]]){
   if(u[w]===-1){u[w]=u[Q[j]]^e;Q.push(w)}
   else cycles.push(u[w]^u[Q[j]]^e);
  }
 }
 const b=basis(cycles);
 if(b.length>before){births.push(n);before=b.length;}
 const bn=base.filter((_,i)=>births[i]!==undefined);
 check(basis(b.concat(bn)).length===b.length&&basis(bn).length===b.length);
}
check(births.join()==="15,19,20,25,29");
const necklace=[1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15];
check(new Set(necklace).size===32);
const freq=Array(6).fill(0);
for(let i=0;i<32;i++){const k=Math.sqrt(necklace[i]+necklace[(i+1)%32]);check(Number.isInteger(k));freq[k-2]++;}
check(freq.join()==="0,2,4,6,12,8");
console.log("square-sum births",births,"Rédei fibre histogram",hist,"class and 163 lift checks passed");