
function permutations(n){const out=[];function go(a,s){if(a.length===n){out.push(a);return}for(let i=0;i<n;i++)if(!(s>>i&1))go([...a,i],s|1<<i)}go([],0);return out}
const n=5,PERM=permutations(n),F=[],E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){E.push([i,j]);if(j-i>1)F.push([i,j])}
function board(z){const A=Array.from({length:5},()=>Array(5).fill(0));for(let [i,j] of E){const y=j===i+1?1:z>>F.findIndex(([p,q])=>p===i&&q===j)&1;A[i][j]=y;A[j][i]=1-y}return A}
function canon(A,rev){
 let b=1025;for(let p of PERM){let z=0;for(let [i,j] of E)z=2*z+(A[p[i]][p[j]]^rev);b=Math.min(b,z)}return b
}
let C=new Map(),joint=new Map(),bias={};
for(let z=0;z<64;z++){
 const A=board(z),c=Math.min(canon(A,0),canon(A,1));
 const v=A.reduce((h,row,i)=>h|((row.reduce((a,b)=>a+b,0)&1)<<i),0);
 const weight=v.toString(2).split("1").length-1,g=weight===2?20:12;
 bias[g]=(bias[g]||0)+1;
 (C.get(c)??C.set(c,{m:[],g,v:new Set()}).get(c)).m.push(z);C.get(c).v.add(v);
 let k=c+","+v;(joint.get(k)??joint.set(k,[]).get(k)).push(z)
}
let pairs={};for(let z of joint.values())pairs[z.length]=(pairs[z.length]||0)+1;
const h={F,bias,nodes:[...C.entries()].sort((a,b)=>a[0]-b[0]).map(([c,v])=>[c,v.m.length,v.g,v.v.size]),pairs,examples:[...joint.values()].filter(x=>x.length>=2)};

const ck=(ok,s)=>{if(!ok)throw Error(s)};
ck(C.size===10&&joint.size===46&&pairs[1]===30&&pairs[2]===14&&pairs[3]===2,"marked census");
for(let z=0;z<64;z++){
 const A=board(z);for(let x=0;x<32;x++){
 let lhs=0,rhs=0,k=0;
 for(let i=0;i<5;i++)if(x>>i&1){
   k++;rhs^=A[i].reduce((s,v)=>s+v,0)&1;
   for(let j=0;j<5;j++)if(!(x>>j&1))lhs^=A[i][j];
 }
 ck(lhs===(rhs^((k*(k-1)/2)&1)),"cut parity law");
 }
 const deck=Array.from({length:32},(_,x)=>A.reduce((s,row,i)=>s+(x>>i&1?row.reduce((t,v,j)=>t+(!(x>>j&1)?v:0),0):0),0)&1);
 ck(deck.filter(x=>!x).length===C.get(Math.min(canon(A,0),canon(A,1))).g,"Walsh signs");
}

{

const bm=(x,m)=>(x%m+m)%m;
function pw(x,n,m){let y=1n;for(;n;n>>=1n,x=x*x%m)if(n&1n)y=y*x%m;return y}
function prime(x){
 if(x<2n)return false;
 for(let p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(x%p===0n)return x===p;
 let s=0,d=x-1n;while(!(d&1n)){d>>=1n;s++}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){if(a%x===0n)continue;let z=pw(a,d,x);if(z===1n||z===x-1n)continue;let w=1;for(;w<s;w++){z=z*z%x;if(z===x-1n)break}if(w===s)return false}
 return true;
}
function gw(a,b){if(!b)return [a,1n,0n];const [d,x,y]=gw(b,a%b);return [d,y,x-a/b*y]}
const inv=(a,p)=>bm(gw(a,p)[1],p), leg=(a,p)=>pw(a,(p-1n)/2n,p)===1n?1:-1;
const bits=45, F=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]];
function dir(i,j){const k=F.findIndex(x=>x[0]===i&&x[1]===j);return (j===i+1||((bits>>k)&1))?1:-1}
let P=[];
for(let j=0;j<4;j++){
 for(let p=11n; ;p+=8n)if(prime(p)&&!P.includes(p)&&P.every((u,i)=>leg(p,u)===dir(i,j))){P.push(p);break}
}
let q=45n,W0=1000000n, r=bm(q*inv(11n,W0),W0),c=3n+8n*r,m=8n*W0;
for(let [i,p] of P.entries()){
 let u=1n;while(leg(u,p)!==dir(i,4))u++;
 c+=m*bm((u-c)*inv(m,p),p);m*=p;
}
let p=c;while(!prime(p))p+=m;
let W=11n*(p-3n)/8n;
const C=x=>String(x).split("").reduce((s,t)=>s+Number(t)**3,0);
const orb=x=>{let a=[];for(;!a.includes(x);x=C(x))a.push(x);return a.slice(a.indexOf(x))};
let res={P:P.map(String),p:String(p),sqrt:String(BigInt(Math.ceil(Math.sqrt(Number(p))))),W:String(W), CRT:m.toString(), basin:[orb(605530n*q),orb(606285001n*q)],scores: P.map((u,i)=>leg(p,u))};


const suff=p-1n,fac=[2n,3n,11n,163n,307n,521n,994237n];
ck(fac.reduce((a,b)=>a*b,1n)===suff,"prime factorization");
for(let f of fac)for(let j=2n;j*j<=f;j++)ck(f%j!==0n,"trial primes");
ck(pw(2n,suff,p)===1n&&fac.every(f=>gw(pw(2n,suff/f,p)-1n,p)[0]===1n),"deterministic prime certificate");
ck(W%1000000n===45n&&W%64n===45n&&W%11n===0n,"prime and shared suffix");
ck(orb(605530n*q)[0]===153&&orb(606285001n*q+1n)[0]===370,"distinct decimal basins");
for(let d=1;d<=15;d++){
 let n=2**d,x=0,i=0;
 do{x=(9*x+33)%n;i++;ck(i<=n,"clock bounds")}while(x!==0);
 ck(i===n,"full cycle");
}
console.log(JSON.stringify({census:h,example:{...res,guardedBasin:orb(606285001n*q+1n)}}));
}