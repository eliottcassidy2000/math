// Exact sanity checks and explicit constructions for the note.
const assert = (ok) => { if (!ok) throw Error("check failed"); };
function binom(n,k){
 if(k<0||k>n)return 0n;
 let p=1n; for(let i=1;i<=k;i++)p=p*BigInt(n-k+i)/BigInt(i);return p;
}
const tri=n=>binom(n+1,2), tetra=n=>binom(n+2,3), hex=n=>BigInt(n*(2*n-1));
const P=(m,n)=>BigInt(n)+BigInt(m-2)*binom(n,2);
let hsum=0n,other=0n,split=0n;
for(let n=1;n<=200;n++){
 hsum+=hex(n);other+=tri(2*n);split+=tri(n);
 assert(hex(n)===tri(2*n-1)&&hex(n)===tetra(2*n-1)-tetra(2*n-2));
 assert(tetra(2*n)===2n*(hsum+tri(n))&&tetra(2*n-1)===2n*hsum-BigInt(n*n));
 assert(other-hsum===2n*tri(n)&&hsum===4n*split-3n*tri(n));
}
for(let k=1;k<=6;k++){
 const a=[];
 for(let N=0;N<=50;N++){
  let s=0n;for(let d=0;k*d<=N;d++)s+=binom(N-(k-1)*d,d);
  assert(s===(N===0?1n:((a[N-1]??0n)+(a[N-k]??0n))));
  a.push(s);
 }
}
function cell(w){
 if(w%4===2)return [...cell(w-1),...cell(1)];
 return w%2? [[(w+1)/2,(w-1)/2]]:[[w/4+1,w/4-1]];
}
for(let w=1;w<=250;w++){
 let delta=0n;
 for(const [r,s] of cell(w)){
  const c=r+2;
  const q=(m,t)=>P(m,c+t)+P(m,c-t);
  delta+=(q(6,r)+q(5,s))-(q(5,r)+q(6,s));
 }
 assert(delta===BigInt(w));
}
function host(length){
 // vertices 0,...,length-1 are the basic contacts along the ring
 let next=length;
 const supports=Array.from({length},(_,i)=>[(i+length-1)%length,i]);
 for(let i=0;i+1<length;i+=2){supports[i].push(next);supports[i+1].push(next++);}
 supports[length-1].push(next++);
 const arcs=new Map();
 for(const row of supports){
  let cycle=row.slice(),shared=cycle.slice(0,2).find(x=>supports.some(other=>other!==row&&other.includes(x)&&other.includes(cycle[2])));
  if(shared!==undefined){
   const other=cycle.find(x=>x!==shared&&x!==cycle[2]);
   cycle=[shared,cycle[2],other];
  }
  for(let i=0;i<3;i++){
   const a=cycle[i],b=cycle[(i+1)%3],key=Math.min(a,b)+":"+Math.max(a,b),sense=a<b;
   assert(!arcs.has(key)||arcs.get(key)===sense);
   arcs.set(key,sense);
  }
 }
 for(let i=0;i<length;i++)for(let j=i+1;j<length;j++){
  const overlap=supports[i].some(v=>supports[j].includes(v));
  assert(overlap===(j-i===1||j-i===length-1));
 }
 assert(next===Math.ceil(3*length/2));
 return next;
}
for(let n=5;n<=101;n+=2){
 host(n);
 let val1=0n,val2=0n;
 for(let k=0;k<=Math.floor(n/2);k++){
  const count=BigInt(n)*binom(n-k,k)/BigInt(n-k);
  val1+=count;val2+=count<<BigInt(k);
 }
 let a=2n,b=1n; for(let i=0;i<n;i++)[a,b]=[b,a+b];
 assert(val1===a && val2===(1n<<BigInt(n))-1n);
}

function c5host(){
 const n=8;
 // Vertices 0..4 are ring contacts, 5 and 6 double the edges (0,1) and
 // (2,3) of the conflict ring, and 7 is private to site 4.
 const cycles=[[0,5,4],[0,5,1],[2,6,1],[2,6,3],[3,4,7]];
 const rows=new Uint8Array(n), pinned=new Uint8Array(n);
 for(const c of cycles)for(let i=0;i<3;i++){
  const u=c[i],v=c[(i+1)%3];
  if(rows[v]>>u&1)throw Error("inconsistent pins");
  rows[u]|=1<<v;pinned[u]|=1<<v;pinned[v]|=1<<u;
 }
 const free=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(pinned[i]>>j&1))free.push([i,j]);
 const paths=new Uint32Array((1<<n)*n);
 function count(a){
  for(let s=1;s<1<<n;s++)for(let v=s;v;v&=v-1){
   const bv=v&-v,j=31-Math.clz32(bv),prev=s^bv;let t=0;
   if(!prev)t=1;
   else for(let p=prev&~a[j];p;p&=p-1)t+=paths[prev*n+31-Math.clz32(p&-p)];
   paths[s*n+j]=t;
  }
  let sum=0;for(let j=0;j<n;j++)sum+=paths[((1<<n)-1)*n+j];return sum;
 }
 let min=Infinity,countMin=0,witness=null;
 for(let mask=0;mask<1<<free.length;mask++){
  const a=rows.slice();
  for(let k=0;k<free.length;k++){const [i,j]=free[k];if(mask>>k&1)a[i]|=1<<j;else a[j]|=1<<i;}
  const h=count(a);
  if(h<min){min=h;countMin=0;witness=[...a];}
  if(h===min)countMin++;
 }
 return {min,countMin,witness,free:free.length};
}
const c5=c5host();
assert(c5.min===149 && c5.countMin===2 && c5.free===15);
assert(JSON.stringify(c5.witness)===JSON.stringify([32,5,97,55,199,18,43,111]));
console.log("Verified simplex, polygon, marked-cycle and C5 completion certificates.");
