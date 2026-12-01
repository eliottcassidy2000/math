
const assert=(p,m)=>{if(!p)throw Error(m)};
function board(n,mask){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if(j===i+1||!(mask>>k++&1))a[i][j]=1;
   else a[j][i]=1;
 } return a;
}
function count(a){
 const n=a.length,M=1<<n; let d=new Float64Array(n*M);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(d[s*n+i])
  for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];
 return d.slice(-n).reduce((x,y)=>x+y,0);
}
function clone(a,v,m){
 const idx=a.map((_,i)=>i).concat(Array(m-1).fill(v));
 return idx.map((i,p)=>idx.map((j,q)=>i===j?+(p<q):a[i][j]));
}
function degree(a,v){return a[v].reduce((x,y)=>x+y,0)}

const seeds=[[5,13,2,13,6],[7,821,5,91,42]];
for(const [n,mask,v,h,b] of seeds){
 const a=board(n,mask);
 assert([1,n-2].includes(degree(a,v)),"degree");
 for(let m=1;m<=5;m++)assert(count(clone(a,v,m))===h+b*(2**m-2),"clone");
}
assert(count(board(7,59))===35,"35");
assert(count(board(8,38))===63,"63");
for(let r=1,M=7;r<=5;r++,M*=7){
 const units=[1,9,3,11,5,13], seen=new Set();
 for(let m=1,a=2;m<=3*M/7;m++,a=2*a%M){
  const h=(6*a+1)%M;
  if(m%3===0)seen.add(h);
  if(m%3===1)for(const unit of units)seen.add(unit*h%M);
 }
 assert(seen.size===M,"all residues mod 7^r");
}
const mod=(x,n)=>(x%n+n)%n;
for(const t of [1,3,9]){
 const N=21*t;
 for(const full of [false,true]){
  const dif=full?new Set(Array.from({length:N},(_,i)=>i).filter(i=>i%3===1&&[1,2,4].includes(i%7))):new Set([1,4,N-5]);
  const edge=(i,j)=>dif.has(mod(j-i,N))||dif.has(mod(i-j,N));
  let E=0,F=0;
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(edge(i,j)){
   E++;
   for(let k=j+1;k<N;k++)if(edge(i,k)&&edge(j,k))F++;
  }
  assert(E===(full?63*t*t:3*N)&&F===(full?42*t*t*t:2*N),"face vector");
  if(full&&t===3)assert(N-E+F+1===631,"beta2");
  console.log({t,full,N,E,F});
 }
}
console.log("Exact clone counts, 35 and 63, paired residue coverage through 7^5 and flag face vectors: OK");

assert(count(board(4,2))===5&&count(board(5,6))===11&&count(board(5,13))===13,"small unit witnesses");
const f=new Map();
for(let n=3;n<=7;n++)for(let mask=0;mask<2**((n-1)*(n-2)/2);mask++){
 const a=board(n,mask), h=count(a);
 for(let v=0;v<n;v++)if([1,n-2].includes(degree(a,v))){
  const b=(count(clone(a,v,2))-h)/2;
  if(b&&!f.has(h+":"+b))f.set(h+":"+b,[h,b]);
 }
}
const pairs=[...f.values()].filter(([h,b])=>f.has(7*h+":"+7*b));
assert(f.size===238&&JSON.stringify(pairs)==="[[13,6]]","size-seven census");
console.log("238 signatures; unique ratio-seven pair starts at (13,6).");
