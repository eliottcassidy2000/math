
function board(n,mask){
 const a=Array.from({length:n},()=>Array(n).fill(0)); let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  if(j===i+1||!(mask>>k++&1))a[i][j]=1;else a[j][i]=1;
 return a;
}
function ends(a){
 const n=a.length,M=1<<n,d=new Float64Array(n*M);
 const out=a.map(r=>r.reduce((s,b,i)=>s|b<<i,0));
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let b=s;b;){
  const x=b&-b,i=31-Math.clz32(x);b-=x;
  const v=d[s*n+i];
  if(v)for(let c=out[i]&~s;c;){const y=c&-c;c-=y;d[(s|y)*n+31-Math.clz32(y)]+=v;}
 }
 return d;
}
function apexPolynomial(a,E){
 const n=a.length,M=1<<n;
 const S=ends(a.map((r,i)=>r.map((_,j)=>a[j][i])));
 const H=E.slice(-n).reduce((x,y)=>x+y,0);
 const L=Array.from({length:n},()=>Array(n).fill(0));
 for(let s=1;s<M-1;s++){
 const t=(M-1)^s;
 for(let i=0;i<n;i++)if(E[s*n+i])for(let j=0;j<n;j++)
  L[i][j]+=E[s*n+i]*S[t*n+j];
 }
 return {H,e:E.slice(-n),f:S.slice(-n),L};
}
function apex(a,s){
 const n=a.length;
 return a.map((r,i)=>r.concat([(s>>i)&1])).concat([a.map((_,i)=>1-((s>>i)&1)).concat([0])]);
}
function evaluate(q,s){
 let h=0,n=q.e.length;
 for(let i=0;i<n;i++){
  if(s>>i&1){
    h+=q.e[i];for(let j=0;j<n;j++)if(!(s>>j&1))h+=q.L[i][j];
  }else h+=q.f[i];
 }
 return h;
}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}

function hamilton(a){return ends(a).slice(-a.length).reduce((s,x)=>s+x,0);}
function inflate(a,v){
 const ix=a.map((_,i)=>i).concat(v);
 return ix.map((i,p)=>ix.map((j,q)=>i===j&&i===v?+(p<q):a[i][j]));
}
function degree(a,v){return a[v].reduce((s,x)=>s+x,0);}

const assert=(b,m)=>{if(!b)throw Error(m)};
const upper=board(7,821), sub=[[],[2],[3],[2,3]];
const expect=[[91,42],[29,13],[25,12],[13,6]];
for(let i=0;i<sub.length;i++){
 const I=upper.map((_,u)=>u).filter(u=>!sub[i].includes(u)), a=I.map(u=>I.map(v=>upper[u][v])),v=I.indexOf(5);
 const h=hamilton(a),b=(hamilton(inflate(a,v))-h)/2;
 assert(degree(a,v)===1&&[h,b].join()===expect[i].join(),"two-contact transfer");
}
const flipped=upper.map(r=>[...r]);flipped[2][3]=0;flipped[3][2]=1;
assert(hamilton(flipped)===73&&hamilton(inflate(flipped,5))===139,"mutual flip");
const bank=[[5,6,2,46],[13,6,21,37],[19,6,10,48],[29,7,51,37],[31,7,109,86],[37,7,22,73],
[41,7,49,33],[47,7,24,109],[53,7,117,100],[59,7,125,107],[71,7,365,99]];
for(const [p,n,m,s] of bank){
 const a=board(n,m),q=apexPolynomial(a,ends(a));
 assert(q.H===p&&evaluate(q,s)===7*p&&hamilton(apex(a,s))===7*p,"prime bank");
}
console.log("Two-contact signature, mutual arc edit, and eleven one-apex prime witnesses: OK.");
if(typeof process!=="undefined"&&process.argv.includes("--scan")){
 const results=new Map(),sync=[];
 for(let n=3;n<=7;n++)for(let m=0;m<2**((n-1)*(n-2)/2);m++){
  const a=board(n,m), E=ends(a),h=E.slice(-n).reduce((x,y)=>x+y,0);
  const marks=a.map((_,i)=>i).filter(i=>[1,n-2].includes(degree(a,i)));
  const wantPrime=prime(h)&&!results.has(h);
  if(!wantPrime&&(!marks.length||h<=3))continue;
  const q=apexPolynomial(a,E);
  for(let s=1;s<(1<<n)-1;s++)if(evaluate(q,s)===7*h){
   if(wantPrime&&!results.has(h))results.set(h,[n,m,s]);
   const z=apex(a,s);
   for(const v of marks)if([1,n-1].includes(degree(z,v))){
    const b=(hamilton(inflate(a,v))-h)/2;
    if(b&&(hamilton(inflate(z,v))-7*h)/2===7*b)sync.push([n,m,v,s]);
   }
  }
 }
 assert([...results.keys()].sort((x,y)=>x-y).join()===bank.map(r=>r[0]).join()&&!sync.length,"full scan");
 console.log("Complete prime-hit set through seven input vertices:",[...results.keys()].sort((x,y)=>x-y));
}
