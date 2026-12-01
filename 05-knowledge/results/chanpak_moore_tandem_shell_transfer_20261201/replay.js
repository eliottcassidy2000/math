
function board(n,mask){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  if(j===i+1||!(mask>>k++&1))a[i][j]=1;else a[j][i]=1;
 return a;
}
function count(a){
 const n=a.length,M=1<<n; let d=new Float64Array(n*M);
 const outs=a.map(row=>row.reduce((b,x,j)=>b|(x<<j),0));
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let b=s;b;){let x=b&-b,i=31-Math.clz32(x);b-=x;
   const v=d[s*n+i]; if(v)for(let c=outs[i]&~s;c;){let y=c&-c;c-=y;d[(s|y)*n+31-Math.clz32(y)]+=v;}
 }
 return d.slice(-n).reduce((x,y)=>x+y,0);
}
function clone(a,v,m,w,k,flip=-1){
 const idx=a.map((_,i)=>i).concat(Array(m-1).fill(v),Array(k-1).fill(w));
 return idx.map((i,p)=>idx.map((j,q)=>i===j?+(p<q):a[i][j]));
}
function bound(a,v,w){
 const n=a.length,out=a[v].reduce((x,y)=>x+y,0);
 return (out===1&&!a[v][w])||(out===n-2&&a[v][w]);
}

function profile(a) {
 const n=a.length,M=1<<n,h=new Float64Array(M),d=new Float64Array(n*M);
 const out=a.map(row=>row.reduce((b,x,j)=>b|(x<<j),0));
 h[0]=1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let b=s;b;){
  const x=b&-b,i=31-Math.clz32(x);b-=x;
  const v=d[s*n+i];h[s]+=v;
  if(v)for(let c=out[i]&~s;c;){const y=c&-c;c-=y;d[(s|y)*n+31-Math.clz32(y)]+=v;}
 }
 let f=0;for(let s=0;s<M;s++)f+=h[s]*h[M-1-s];
 return [h[M-1],f];
}
const prime=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p);

const assert=(x,m)=>{if(!x)throw Error(m)};
const list=n=>Array.from({length:n},(_,i)=>i);
const sum=a=>a.reduce((x,y)=>x+y,0);
function mk(k){
 if(k===3){
  const p=[];
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)p.push([i,j]);
  const m=p.map(a=>p.map(b=>+(a.every(x=>!b.includes(x)))));
  const rot=x=>x<3?(x+1)%3:x, perm=p.map(a=>p.findIndex(b=>a.every(x=>b.includes(rot(x)))));
  return [m,p,perm];
 }
 const p=list(50).map(x=>[+(x>=25),Math.floor(x/5)%5,x%5]);
 return [p.map(([a,i,x])=>p.map(([b,j,y])=>a===b?+(i===j&&[a?2:1,a?3:4].includes((x-y+5)%5)):(a?+(x===(y+i*j)%5):+(y===(x+i*j)%5)))),p];
}
function shell(A,F){
 const k=sum(A[0]),d=sum(F.map(y=>A[F[0]][y])),s=F.length;
 const groups=F.map(i=>list(A.length).filter(j=>!F.includes(j)&&A[i][j]));
 const B=groups.flat(),R=list(A.length).filter(i=>!F.includes(i)&&!B.includes(i));
 assert(new Set(B).size===B.length&&B.length===s*(k-d),"shell size");
 assert(R.every(i=>groups.every(g=>sum(g.map(j=>A[i][j]))===1)),"one per fiber");
 for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j++){
  let b=B[i],c=B[j],g=sum(R.map(r=>A[b][r]*A[c][r]));
  let t=1+(k-1)*(i===j)-A[b][c]-sum(B.map(r=>A[b][r]*A[c][r]))-(Math.floor(i/(k-d))===Math.floor(j/(k-d)));
  assert(g===t,"shell Gram");
 }
 return {groups,B,R};
}
const [P,p,perm]=mk(3), [HS,h]=mk(7);
for(const A of [P,HS]){
 const k=sum(A[0]);
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)
  assert(sum(A[i].map((x,l)=>x*A[l][j]))+A[i][j]-(k-1)*(i===j)===1,"Moore");
}
const C5=shell(HS,list(5)), P10=shell(HS,list(50).filter(i=>Math.floor(i/5)%5===0));
assert(C5.R.length===20&&P10.R.length===0,"known shell shapes");
for(let i=1;i<=4;i++)for(const b of C5.B)
 assert(sum(C5.R.filter(r=>Math.floor(r/5)===i).map(r=>HS[b][r]))===1,"four pentagon components");
console.log("Hoffman–Singleton shells: 25+20 around a pentagon; 40+0 around a Petersen.");

const mod3=x=>(x%3+3)%3;
const fixed=p.findIndex(a=>a.every(x=>x>=3)), orbs=[];
for(let v=0;v<10;v++)if(v!==fixed&&!orbs.flat().includes(v))orbs.push([v,perm[v],perm[perm[v]]]);
const ord=orbs.map((o,i)=>[i,P[fixed][o[0]]]).sort((x,y)=>y[1]-x[1]).map(x=>x[0]);
let [u,v,w]=ord;
function offsets(i,j){return list(3).filter(t=>P[orbs[i][0]][orbs[j][t]]);}
const miss=list(3).find(x=>!offsets(v,w).includes(x));
orbs[w]=list(3).map(i=>orbs[w][(i+miss)%3]);
const target=[offsets(u,v)[0],offsets(u,w)[0]];
assert(offsets(v,w).join()==="1,2","gauged double");
assert(target[0]===target[1],"positive model obeys homogeneous transport");
let yes=0;
for(const a of list(3))for(const b of list(3)){
 const candidates=(s,t)=>[1,2].map(x=>mod3(t+x)).concat([s]);
 const valid=new Set(candidates(a,b)).size===3&&new Set(candidates(b,a)).size===3&&new Set([1,2,mod3(b-a)]).size===3;
 assert(valid===(a===b),"phase criterion");
 yes+=+valid;
}
console.log("Petersen order-3 quotient: three valid assignments, one after phase gauge.");

const summary=[];
const primes=new Set();
for(let n=1;n<=7;n++){
 const seen=new Set();
 for(let mask=0;mask<2**((n-1)*(n-2)/2);mask++){
  const [a,b]=profile(board(n,mask)),x=a+6*b;
  seen.add(x);
  if(prime(x))primes.add(x);
  if(n===4)assert(b-2*a>4*a,"order four P2/H");
  if(n===5)assert(b-2*a>4*a,"order five P2/H");
 }
 summary.push([n,seen.size,Math.min(...seen),Math.max(...seen)]);
}
assert(primes.size===38&&Math.max(...primes)===10273,"prime census");
for(const [n,mask,v,h,B,C] of [[5,13,2,104,100,28],[7,821,5,1256,1156,324]]){
 for(let m=1;m<=4;m++){
  const [H,F]=profile(clone(board(n,mask),v,m,0,1));
  assert(F===h+B*(2**m-2)+C*(3**m-3*2**m+3),"second readout");
 }
}
for(let mask=0;mask<8;mask++){
 const a=board(4,mask); if(count(a)!==5)continue;
 for(let v=0;v<4;v++)assert([2,3].includes((count(clone(a,v,2,0,1))-5)/2),"H=5 signature");
}
for(const [n,mask] of [[1,0],[4,2],[6,8],[7,85]]){
 const a=board(n,mask), [H,F]=profile(a), expected=H+6*F;
 for(const [k,b,v,ratio] of [[5,13,2,1],[7,821,5,7]]){
   const s=board(k,b), idx=s.map((_,i)=>i).concat(Array(n-1).fill(v));
   const marks=idx.map((i,p)=>i===v?p:-1).filter(p=>p>=0);
   const g=idx.map((i,p)=>idx.map((j,q)=>i===j&&i===v?a[marks.indexOf(p)][marks.indexOf(q)]:s[i][j]));
   assert(count(g)===ratio*expected,"actual arbitrary filling");
 }
}
console.log("Payload census:",summary,primes.size,"prime pairs");
const map=new Map();
for(let n=4;n<=7;n++)for(let mask=0;mask<2**((n-1)*(n-2)/2);mask++){
 const a=board(n,mask);let h;
 for(let v=0;v<n;v++)for(let w=v+1;w<n;w++)if(bound(a,v,w)&&bound(a,w,v)){
  h??=count(a);
  const b=(count(clone(a,v,2,w,1))-h)/2,c=(count(clone(a,v,1,w,2))-h)/2;
  if(!b||!c)continue;
  const d=(count(clone(a,v,2,w,2))-h-2*b-2*c)/4;
  const vec=[h,Math.min(b,c),Math.max(b,c),d];
  if(!map.has(vec.join()))map.set(vec.join(),vec);
 }
}
assert(map.size===145&&[...map.values()].every(v=>!map.has(v.map(x=>7*x).join())),"two-port census");
console.log("Two live external marks through seven vertices: 145 signatures, no ratio-seven pair.");
