"use strict";
const assert=(x)=>{if(!x)throw Error("failed assertion")};const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};

const A=[16,5,17,7,74,31,175,63];
function add(a,b){return [...a.map((r,i)=>r|(((b>>i&1)^1)<<a.length)),b];}
function H(a){let n=a.length,F=(1<<n)-1,D=new Int32Array((F+1)*n),ans=0;for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){let k=31-Math.clz32(x&-x),v=D[s*n+k];if(v)for(let y=a[k]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}for(let j=0;j<n;j++)ans+=D[F*n+j];return ans;}
function ext(a,u,t){const n=a.length;while(t--){a=add(a,u)}return a}
// Note: more recent clones are beaten by all older clones (zero old-clone bits in u).
function cutMatch(a,u){let b=a.map((r,i)=>u>>i&1?r&~u:0),B=[];for(let i=0;i<b.length;i++)for(let x=b[i];x;x&=x-1)B.push([i,x&-x]);return B.some(([i,b])=>B.some(([j,c])=>j!==i&&b!==c))?2:B.length?1:0;}
function flip(a,i,j){let x=[...a];x[i]^=1<<j;x[j]^=1<<i;return x}

function make(a,t,mode) {
  const b=a+1,p=a+b,n=p+1+t,r=Array(n).fill(0);
  const put=(i,j)=>r[i]|=1<<j;
  for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)put(i,j);
  for(let i=0;i<p;i++){let beats=i===0||(mode==="old"&&(i===b-1||i===b));if(beats)put(p,i);else put(i,p);}
  for(let x=p+1;x<n;x++){for(let i=0;i<p;i++)if(i<b)put(i,x);else put(x,i);if(mode==="old")put(x,p);else put(p,x);for(let j=x+1;j<n;j++)put(x,j);}
  return r;
}
function paths(r){const R=[];function rec(w,m){if(w.length===r.length){R.push(w);return;}for(let i=0;i<r.length;i++)if(!(m>>i&1)&&(!w.length||(r[w.at(-1)]>>i&1)))rec([...w,i],m|(1<<i));}rec([],0);return R;}
function tags(a,mode){
  const b=a+1,p=a+b,x=p+1,y=x+1,T=[];
  for(const w of paths(make(a,2,mode))){
    const i=w.indexOf(x),j=w.indexOf(y);if(j<=i+1)continue;
    const B=w.slice(0,i).filter(v=>v<b).reduce((s,v)=>s|(1<<v),0);
    let A=w.slice(i+1,w.indexOf(p)).filter(v=>v>=b&&v<p).reduce((s,v)=>s|(1<<(v-b)),0);
    if(mode==="old")A^=1; // Translate local addresses by {A_0}.
    T.push([B,A]);
  }
  return T.map(x=>x.join(",")).sort();
}
for(let a=2;a<=4;a++){
  const C=2**(2*a)-1,b=a+1;eq(H(make(a,0,"old")),C);
  for(let t=1;t<=4;t++){eq(H(make(a,t,"old")),1+C*2**t);eq(H(make(a,t,"new")),3+C*2**t);}
  const regular=Array.from({length:1<<(b-1)},(_,i)=>2*i);
  for(const [mode,model] of [["old",[...regular,(1<<(b-1))-1]],["new",[...regular,(1<<b)-1]]]){
    const T=model.flatMap(B=>Array.from({length:(1<<a)-1},(_,j)=>[B,j+1].join(","))).sort();eq(tags(a,mode),T);
  }
}
const isPrime=n=>n>1&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
eq(Array.from({length:10},(_,i)=>100+i).filter(isPrime),[101,103,107,109]);
eq(Array.from({length:39},(_,i)=>10001+i).filter(isPrime),[10007,10009,10037,10039]);
eq(Array.from({length:100},(_,i)=>i).filter(isPrime).length,25);
eq(Array.from({length:24},(_,i)=>i).filter(isPrime).length,9);
const oddStep=(x,e)=>{const y=(3*x+1)/2**e;assert(Number.isInteger(y)&&(y&1));return y;};
for(let j=0;j<=100;j++){const n=27+32*j,z=oddStep(n,1),w=oddStep(z,2),v=oddStep(w,1);eq([z,w,v],[41+48*j,31+36*j,47+54*j]);eq(16*v,27*n+23);}
assert([59,89,67,101].every(isPrime));
eq([101,103,107,109].filter(p=>(p-47)%54===0),[101]);
let prefixes=new Map();
for(let i=0;i<8;i++)for(let j=0;j<8;j++){
  let d=Array.from({length:3},(_,k)=>((j>>k)&1)-((i>>k)&1));
  prefixes.set(d.join(","),(prefixes.get(d.join(","))??0)+1);
}
eq(prefixes.size,27);
for(const [word,n] of prefixes)eq(n,2**word.split(",").filter(x=>x==="0").length);
const V=flip(flip(A,2,4),5,6);
eq(cutMatch(V,2),1);
for(let t=1;t<=4;t++)eq(H(ext(V,2,t)),7+63*2**t);
const C=[16,21,17,23,64,31,175,63];
eq(flip(flip(A,1,4),3,4),C);
for(let t=1;t<=4;t++){eq(H(ext(A,23,t)),1+63*2**t);eq(H(ext(C,7,t)),3+63*2**t);}
console.log("PASS: actual two-run port bijections, both repunit rails, the 63 edits, and exact prime/Collatz controls");
