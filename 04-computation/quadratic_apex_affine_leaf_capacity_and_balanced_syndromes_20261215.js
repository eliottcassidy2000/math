// Standalone Node.js replay.
function replay(){
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const choose=(n,k)=>{if(k>n||k<0)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
const V=(n,t)=>Array.from({length:t+1},(_,i)=>choose(n,i)).reduce((a,b)=>a+b,0);
function rank(A){const B=[];let count=0;for(let x of A)while(x){let k=31-Math.clz32(x);if(B[k]===undefined){B[k]=x;count++;break;}x^=B[k];}return count;}
let s=57311;
const rand=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>8)%n;};
let monochrome=0,banks=0;
for(let r=1;r<=4;r++)for(let rad=0;rad<=1;rad++)for(let t=1;t<=2;t++)for(let it=0;it<50;it++){
 const n=2*r+rad,k=1+rand(n+2),A=Array.from({length:k},()=>rand(1<<n)),rho=rank(A);
 const W=Array.from({length:1<<k},(_,i)=>i).filter(x=>pop(x)<=t),C=[new Int32Array(1<<k),new Int32Array(1<<k)];
 for(let x=0;x<1<<n;x++){
  let y=0;for(let i=0;i<k;i++)y|=(pop(x&A[i])&1)<<i;
  const q=(pop(x&(x>>r)&((1<<r)-1))&1)^((x>>(2*r))&rad);
  for(const e of W)C[q][y^e]++;
 }
 for(let y=0;y<1<<k;y++)if(Boolean(C[0][y])!==Boolean(C[1][y])){
  const b=C[1][y]?1:0,j=rho-r-rad, num=C[b][y];monochrome++;
  if(j<0)throw Error("too little rank");
  const constantSignCosets=rad?2**(2*j):((2**(2*j)+(b?-1:1)*2**j)/2);
  const max=2**(r-j)*Math.min(V(2*j+rad,t),constantSignCosets);
  if(num>max)throw Error(JSON.stringify({r,rad,t,rho,y,b,num,max}));
 }
 banks++;
}

function upper(r,s,ask,rad){
 const H=Array.from({length:2**s},()=>[]),cols=[];
 for(let b=0;b<s;b++)H[1<<b].push(-1);
 for(let i=0;i<r;i++){
  let c=1;for(let p=2;p<H.length;p++)if(H[p].length<H[c].length)c=p;
  H[c].push(i);cols.push(c);
 }
 let x=0,sy=0;
 for(let i=0;i<r;i++)if(ask(1<<i)){x|=1<<i;sy^=cols[i];}
 for(let b=0;b<s;b++){let M=0;for(let i=0;i<r;i++)if(cols[i]>>b&1)M|=1<<i;if(ask(M))sy^=1<<b;}
 if(sy){
  const ids=H[sy],d=Math.ceil(Math.log2(ids.length));let ix=0;
  for(let j=0;j<d;j++){
   let A=0;for(let p=0;p<ids.length;p++)if((p>>j&1)&&ids[p]>=0)A|=1<<ids[p];
   // A clean XOR tells the bit of the error index, relative to the received shore.
   // If the parity-coordinate candidate has a nonzero index, shift that bit.
   const t=ids.indexOf(-1),z=t>=0?(t>>j&1):0;
   if(z)A=((1<<r)-1)&ids.reduce((a,k,p)=>k>=0&&!(p>>j&1)?a|(1<<k):a,0);
   ix|=(ask(A)^(pop(A&x)&1)^z)<<j;
  }
  if(ids[ix]>=0)x^=1<<ids[ix];
  const L=(x<<r)|(rad<<(2*r));return L?ask(L):0;
 }
 const L=(x<<r)|(rad<<(2*r));if(!L)return 0;
 return +(ask(L)+(ask(L^1)^(x&1))+(ask(L^2)^((x>>1)&1))>=2);
}
let trials=0;
for(const [r,s] of [[2,1],[3,2],[4,2],[5,3],[8,2]])for(let rad=0;rad<=1;rad++){
 const k=r+s+Math.max(3,1+Math.ceil(Math.log2(Math.ceil((r+s)/(2**s-1)))));
 const size=1<<(2*r+rad),J=r<7?size:4096;
 for(let j=0;j<J;j++){
  const x=r<7?j:rand(size),ans=(pop(x&(x>>r)&((1<<r)-1))&1)^((x>>(2*r))&rad);
  for(let e=-1;e<k;e++){let calls=0;const got=upper(r,s,u=>(pop(x&u)&1)^+(calls++===e),rad);if(ans!==got||calls>k)throw Error(JSON.stringify({r,s,rad,x,e,got,ans,calls,k}));trials++;}
 }
}
return {banks,monochrome,trials};
}
console.log(JSON.stringify(replay(),null,2));
