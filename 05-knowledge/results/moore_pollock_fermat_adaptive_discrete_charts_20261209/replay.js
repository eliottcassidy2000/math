"use strict";
// Node.js. No dependencies.
function replayHoffmanSingleton(){

const mod=(x,p)=>(x%p+p)%p;
const A=Array.from({length:50},()=>new Set());
function edge(a,b){A[a].add(b);A[b].add(a)}
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 edge(5*a+b,5*a+mod(b+1,5));edge(25+5*a+b,25+5*a+mod(b+2,5));
 for(let x=0;x<5;x++)edge(25+5*a+b,5*x+mod(a*x+b,5));
}
function ok(v){const s=new Set(v);return v.every(a=>[...A[a]].every(b=>!s.has(b)))}
let S;
outer:for(let j=0;j<3125;j++){let s=[];let n=j;for(let x=0;x<5;x++){let y=n%5;n=Math.floor(n/5);s.push(5*x+y,5*x+mod(y+2,5));}
 const L=Array.from({length:25},(_,i)=>25+i).filter(l=>s.every(a=>!A[a].has(l)));
 for(let m=0;m<2**L.length;m++){const t=L.filter((_,i)=>m>>i&1);if(t.length===5&&ok(t)){S=s.concat(t);break outer}}
}
if(!S)throw Error("No coclique");const outside=A.map((_,i)=>i).filter(x=>!S.includes(x));const blocks=outside.map(i=>S.reduce((mask,a,j)=>mask|(A[i].has(a)?1<<j:0),0));
const K=outside.map(x=>[x,...A[x]].reduce((s,y)=>s|(outside.includes(y)?1n<<BigInt(outside.indexOf(y)):0n),0n));
const rows=[];const FULL=(1<<15)-1;
function part(s,mask){if(s===FULL){rows.push(mask);return}let bit=1;while(bit&s)bit*=2;for(let i=0;i<35;i++)if((blocks[i]&bit)&&!(blocks[i]&s))part(s|blocks[i],mask|1n<<BigInt(i));}
part(0,0n);
let res=0;const can=new Set(),rchoices=[];const ALL=(1n<<35n)-1n;
function solve(s,rr){
 if(s===ALL){res++;for(const x of rr)can.add(x);let sel=0n;for(const row of rr){const idx=K.indexOf(rows[row]);if(idx>=0)sel|=1n<<BigInt(idx)}rchoices.push(sel);return}
 let bit=1n;while(bit&s)bit*=2n;for(let i=0;i<rows.length;i++)if((rows[i]&bit)&&!(rows[i]&s))solve(s|rows[i],rr.concat(i))
}
solve(0n,[]);
if(new Set(K).size!==35)throw Error("bad selected classes");
if(!K.every(x=>rows.includes(x)))throw Error("nonparallel");
const maxSel= Math.max(...rchoices.map(x=>x.toString(2).replace(/0/g,"").length));
const covered=K.filter(x=>can.has(rows.indexOf(x))).length;

const P=[...new Set(rchoices)].filter(x=>x!==0n); const pc=x=>x.toString(2).replace(/0/g,"").length;
const bits=Array.from({length:35},(_,i)=>1n<<BigInt(i));
const C=bits.map(b=>P.filter(p=>p&b));let nodes=0;
function cover(s,d,failed){
 if(s===ALL)return [];
 if(!d||35-pc(s)>7*d)return null;
 if(failed.has(s+";"+d))return null;
 nodes++;
 let list;for(const [i,b] of bits.entries())if(!(s&b)){
 const z=C[i].filter(x=>35-pc(s|x)<=7*(d-1)); if(!list||z.length<list.length)list=z;
 }
 list.sort((a,b)=>pc(s|b)-pc(s|a));
 for(const p of list){const ans=cover(s|p,d-1,failed);if(ans)return [p,...ans]}
 failed.add(s+";"+d);return null;
}
let answer,k;for(k=5;k<=15;k++){answer=cover(0n,k,new Set());if(answer)break}
return {S,classes:rows.length,resolutions:res,covered,maxSel,choiceMasks:P.length,nodes,k,answer:answer?.map(String)};
}
function replayArithmetic(){

const check=(x,m)=>{if(!x)throw Error(m)};
const bn=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):bn(a);
const val=x=>{if(!x)throw Error("zero valuation");let h=0;while(x%2n===0n){h++;x/=2n;}return h};
const pairs=[[641n,6700417n],[274177n,67280421310721n],[59649589127497217n,5704689200685129054721n]];
const fermat=[];
for(const [i,[p,q]] of pairs.entries()){
 const n=i+5,E=2**(n-1),M=1n<<BigInt(E), N=M*M+1n;
 check(p*q===N,"product");
 // Euclidean descent supplies a Gaussian factor of p from the canonical root.
 let U=p,V=M%p;while(V*V>p){[U,V]=[V,U%V]}
 function sqrt(x){if(x<2n)return x;let a=x,b=(a+1n)/2n;while(b<a){a=b;b=(b+x/b)/2n}return a}
 let W=sqrt(p-V*V);check(V*V+W*W===p,"Cornacchia");
 if(V%2n===0n)[V,W]=[W,V];
 let A,B;
 for(const f of [W,-W]){const x=M*V+f,y=V-M*f;if(x%p===0n&&y%p===0n){A=x/p;B=y/p;W=f;break}}
 check(A*A+B*B===q,"complementary factor");
 const c=V*A+W*B,d=V*B-W*A;
 check(c*c+d*d===N,"flipped norm");
 const coords=c%2n!==0n?[bn(c),bn(d)]:[bn(d),bn(c)];
 // Normalize the canonical factor by -i as needed; the Gaussian factor V+iW retains its odd real part.
 check(val(coords[1])===1+val(W)&&val(coords[1])<=E/2,"phase gap"); 
 const inv=(a,m)=>{let [x,y,r,s]=[1n,0n,a,m];while(s){const k=r/s;[r,s]=[s,r-k*s];[x,y]=[y,x-k*y]}check(bn(r)===1n,"invertible");return x*r%m};
 const b=((coords[0]*inv(coords[1],N)%N)+N)%N;
 check((b*b+1n)%N===0n&&gcd(M-b,N)>1n&&gcd(M-b,N)<N,"factor read");
 fermat.push([n,coords.map(String),val(coords[1]),String(gcd(M-b,N))]);
}
const mod=(x,p)=>(x%p+p)%p;
const sums=(A,B,p)=>new Set([...A].flatMap(a=>[...B].map(b=>(a+b)%p)));
const report=[];
for(const p of [5,7,11,13,17,19,23,31,43,61,97]){
 const full=new Set(Array.from({length:p},(_,a)=>mod(a*a*a-a,p)));
 let a=new Set([0]);for(let i=0;i<4;i++)a=sums(a,full,p);
 check(a.size===p,"four other full ports");
 let threshold;
 for(let h=1;h<=p;h++){
  let a=new Set([0]);const xs=Array.from({length:h},(_,i)=>i+1);
  for(let j=0;j<5;j++){
   let xx=xs.filter(x=>j!==0||mod(3*x*x-1,p)!==0);
   a=sums(a,new Set(xx.map(x=>mod(x*x*x-x,p))),p);
  }
  if(a.size===p){threshold=h;break}
 }
 check(threshold!==undefined,"short test");report.push([p,threshold]);
}
const pairsizes=[[15,7,5],[400,57,50]].map(([v,d,m])=>[v,d,m,1+Math.floor(v*(d-1)/(d*d-v))]);
return {fermat,pollockFirstWindow:report,paletteFullClassCaps:pairsizes};
}
const hs=replayHoffmanSingleton();if(hs.k!==6||hs.resolutions!==240||hs.classes!==56)throw Error("unexpected HS result");
console.log(JSON.stringify({hs,arithmetic:replayArithmetic()},null,2));
