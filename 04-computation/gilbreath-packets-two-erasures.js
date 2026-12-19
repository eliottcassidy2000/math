

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function cutColors(D,base=15,strategy="left",collect=false) {
 const source=actual, N=source.length, K=65;
 let live=[[]], A=[], counts=Array(D+1).fill(0), greatest=0, first64=0, banks=[], rowmax=0;
 for(let n=1;n<=N;n++){
   A=step(A,source[n-1]).slice(0,D+1);
   const h=A.length-1, keep=new Map(), masks=new Set();
   const limit=Math.min(h,base);
   for(const d of live)for(let u=A[0]%8||8;u<=36;u+=8){
     const f=[u];let m=0n, ok=true;
     for(let j=1;j<=h;j++){
       const v=Math.abs(f[j-1]-d[j-1]);f.push(v);
       if(n!==j+1 && (v-A[j])%8){
         if(j<=limit){ok=false;break;}
         const e=v^A[j]; if(e&2)m|=1n<<BigInt(2*j-2); if(e&4)m|=1n<<BigInt(2*j-1);
       }
     }
     if(!ok)continue;
     if(m) masks.add(m);
     else keep.set(String.fromCharCode(...f), f);
   }
   if(!keep.size)throw Error("no live states");
   live=[...keep.values()];greatest=Math.max(greatest,live.length);
   if(n>=D+1)for(const f of live)rowmax=Math.max(rowmax,n===D+1?1:f[D]);
   for(let j=1;j<=limit;j++)if(n!==j+1)counts[j]+=2;
   // Keep a cell iff it hits an unhit discarded successor. The order is free.
   let todo=[...masks],chosen=[]; if(strategy==='collect'){banks.push(todo);continue;}
   if(strategy==="optimal"){
     const memo=new Map();
     const solve=raw=>{
       if(!raw.length)return [];
       raw.sort((a,b)=>pop(a)-pop(b)|| (a<b?-1:a>b?1:0));
       const ts=[];for(const m of raw)if(!ts.some(b=>(m&b)===b))ts.push(m);
       const key=ts.join(",");if(memo.has(key))return memo.get(key);
       let m=ts[0],best=null;
       while(m){const b=m&-m;m-=b;const r=[bitindex(b)+1,...solve(ts.filter(w=>!(w&b)))];if(!best||r.length<best.length)best=r;}
       memo.set(key,best);return best;
     };
     chosen=solve(todo);todo=[];
   }else if(strategy==="greedy"){
     while(todo.length){
       const hits=Array(D).fill(0);
       for(const m of todo){let z=m;while(z){const b=z&-z;hits[bitindex(b)]++;z-=b;}}
       let j=hits.indexOf(Math.max(...hits)),b=1n<<BigInt(j);
       if(!hits[j])throw Error("no hit");
       todo=todo.filter(m=>!(m&b));chosen.push(j+1);
     }
   }else{
     const order=Array.from({length:h-limit},(_,i)=>limit+1+i);if(strategy==="right")order.reverse();
     for(const j of order){const b=1n<<BigInt(j-1);const rem=todo.filter(m=>!(m&b));if(rem.length<todo.length){chosen.push(j);todo=rem;}}
   }
   if(todo.length) throw Error("unhit");
   for(const j of chosen)counts[1+((j-1)>>1)]++;
   if(collect)banks.push(chosen);
 }
 return {rowmax,greatest,counts,late:counts.slice(base+1).reduce((a,b)=>a+b,0),total:counts.reduce((a,b)=>a+b,0),banks};
}
const bitindex=(b)=>b.toString(2).length-1;

function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}


const parity=x=>pop(x)&1;
function one(ms){
  const basis=new Map();
  for(let x of ms){
    let b=1;while(x){const y=x&-x;
      if(!basis.has(y)){basis.set(y,[x,b]);break;}
      const [w,c]=basis.get(y);x^=w;b^=c;
    }
    if(!x&&b)return null;
  }
  let sol=0n;
  for(const [y,[x,b]] of [...basis].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(x&sol)!==b)sol|=y;
  return sol;
}
let seed=57498391;
function r32(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return BigInt(seed>>>0);}
function codec(xs){
  if(!xs.length)return [];
  let m=one(xs); if(m!==null)return [m];
  const active=xs.reduce((v,x)=>v|x,0n),cols=[];
  for(let z=active;z;z&=z-1n)cols.push(z&-z);
  let best=null,left=[];
  function offer(a){
    const b=xs.filter(x=>!parity(a&x)), r=one(b);
    if(r!==null){best=[a,r];return true;}
    if(!left.length||b.length<left.length){left=b; m=a;}
    return false;
  }
  for(const k of cols)if(offer(k))return best;
  for(let i=0;i<64;i++)if(offer(active&(r32()|(r32()<<32n)|(r32()<<64n)|(r32()<<96n))))return best;
  const rest=codec(left);return [m,...rest];
}

const wheel={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
function pack(d,n){
 let b=0n;for(let j=1;j<d.length;j++)if(n!==j+1){if(d[j]&2)b|=1n<<BigInt(2*j-2);if(d[j]&4)b|=1n<<BigInt(2*j-1);}return b;
}
function replay(code,early){
 let A=[],live=[{d:[],p:3,bad:false}],reset=0,peak=0;
 for(let n=1;n<=(early?65:N);n++){
   A=step(A,actual[n-1]);const k=code[n-1], y=pack(A,n);
   const packet=k.map(m=>parity(y&m)); const a=A[0]&7;
   const next=new Map();
   for(const {d,p,bad} of live)for(let u=a||8;u<=36;u+=8){
     const q=p+2*u;
     if(early && wheel[n]?.some(r=>q!==r&&q%r===0))continue;
     const f=step(d,u), b=pack(f,n);if(k.some((m,i)=>parity(b&m)!==packet[i]))continue;
     const danger=early&&(bad||f.at(-1)>1), mark=early&&n<13?q:0;
     if(n>65)reset=Math.max(reset,f[64]);
     next.set(String.fromCharCode(...f)+'|'+mark+'|'+(+danger),{d:f,p:mark,bad:danger});
   }
   if(!next.size)throw Error("empty");
   live=[...next.values()];peak=Math.max(peak,live.length);
 }
 if(live.some(s=>s.bad))throw Error("early failure");
 return {reset,peak,last:live.length};
}
const B=(1n<<126n)-1n;
const mismatches=cutColors(64,0,"collect",true).banks.map(a=>[...new Set(a.map(m=>m&B))]);
const codes=mismatches.map(codec);

function tris(ms){
 const M=new Set(ms);
 for(let i=0;i<ms.length;i++)for(let j=0;j<i;j++)if(M.has(ms[i]^ms[j]))return true;
 return false;
}
function shortFour(ms){
 const rows=new Map(),B=[];
 for(const y of ms){
  let x=y,c=0;
  while(x){const k=bitindex(x);if(!rows.has(k)){rows.set(k,[x,c^(1<<B.length)]);B.push(y);break;}const [z,w]=rows.get(k);x^=z;c^=w;}
 }
 const C=Array.from({length:B.length},()=>[]);
 for(let x of ms){let n=0;while(x){const [z,w]=rows.get(bitindex(x));x^=z;n^=w;}
   C[31-Math.clz32(n)].push(n);
 }
 const w=new Uint8Array(B.length),ok=new Uint8Array(32);for(let i=1;i<31;i++)ok[i]=+(pop(BigInt(i))===1||pop(BigInt(i))===4);
 function go(j,used){
  if(j===B.length)return true;
  next:for(let i=0;i<=Math.min(used,4);i++){
   w[j]=1<<i;
   for(let m of C[j]){let v=0;while(m){const k=m&-m;v^=w[31-Math.clz32(k)];m^=k;}if(!ok[v])continue next;}
   if(go(j+1,Math.max(used,i+1)))return true;
  }
  return false;
 }
 if(!go(0,0))return null;
 const image=[7,11,13,14,15],out=[];
 for(let j=0;j<4;j++){
  const m=new Map();
  for(let i=0;i<B.length;i++){
   let x=B[i],b=(image[31-Math.clz32(w[i])]>>j)&1;
   while(x){const y=x&-x;if(!m.has(y)){m.set(y,[x,b]);break;}const [z,c]=m.get(y);x^=z;b^=c;}
   if(!x&&b)throw Error("inconsistent");
  }
  let sol=0n;for(const [y,[x,b]] of [...m].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(x&sol)!==b)sol|=y;
  out.push(sol);
 }
 return out;
}
function hamming(packet){
 let r=1;const n=packet.length;while(2**r<n+r+1)r++;
 const col=[];for(let u=1;col.length<n;u++)if(u&(u-1))col.push(u);
 return packet.concat(Array.from({length:r},(_,j)=>packet.reduce((a,m,i)=>a^((col[i]>>j&1)?m:0n),0n)));
}
let hist={},short=[],nolong=[],lower2=0,upper2=0,reads=0;
for(let n=0;n<N;n++){
 const M=mismatches[n],p=codes[n];let bank=[],lo=0;
 switch(p.length){
 case 0:break;
 case 1:bank=[p[0],p[0],p[0]];lo=3;break;
 default:
  if(p.length===2&&!tris(M)){
   const v=shortFour(M);
   if(v){bank=v;lo=4;short.push(n+1);}else{bank=hamming(p);lo=5;nolong.push(n+1);}
  }else{bank=hamming(p);lo=5;if(!tris(M))throw Error("expected triangle");}
 }
 if(M.some(x=>bank.reduce((a,y)=>a+parity(x&y),0)<3))throw Error("wrong erasure bank");
 lower2+=lo;upper2+=bank.length;reads+=pop(bank.reduce((a,b)=>a|b,0n));
 const k=[lo,bank.length].join();hist[k]=(hist[k]||0)+1;
}
if(short.length!==22||String(nolong)!=="6097"||lower2!==30824||upper2!==31337||reads!==27443)throw Error("erasure census");

function codeN(d){if(d===0)return 0;let r=1;while(2**r<d+r+1)r++;return d+r;}
function clique(ms,cap){
 const M=new Set(ms);let max=1;
 function extend(S,start){
  const d=Math.log2(S.length);if(d>max)max=d;if(d===cap)return;
  for(let j=start;j<ms.length;j++){
   const z=ms[j];if(S.includes(z))continue;
   if(S.every(x=>M.has(x^z)||!(x^z))){extend([...S,...S.map(y=>y^z)],j+1);if(max===cap||++spent>=300)return;}
  }
 }
 let spent=0;
 for(let i=0;i<Math.min(ms.length,128)&&spent<300&&max<cap;i++)extend([0n,ms[i]],i+1);
 return max;
}
let K={};let extra=0,exact=0;
for(let n=0;n<N;n++){
 const d=codes[n].length;if(d<=2)continue;
 const M=mismatches[n],v=clique(M,d),q=codeN(Math.max(2,v));extra+=q-5;exact+=+(v===d);
 const k=[d,v].join();K[k]=(K[k]||0)+1;
}
if(extra!==489||exact!==405||lower2+extra!==31313)throw Error("subspace census");
console.log({lower:lower2+extra,upper:upper2,physical:reads,knownExact:8192-(423-exact),short,nolong,K});
