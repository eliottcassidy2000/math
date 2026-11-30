const assert=require("node:assert/strict");
const r=n=>Array.from({length:n},(_,i)=>i),F=r(5),mod=x=>(x%5+5)%5;
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(x=>[v,...x])):[[]]}
const axes=perm([1,2,3,4]), rows=axes.map(p=>[0,...p]);
let boards=[];
for(const x of axes) for(const y of axes) {
 const u=[0,1,...x.filter(i=>i!==1)],v=[0,...y];
 if(x[0]===1)boards.push(u.map(i=>v.map(j=>mod(i*j))));
}
assert.equal(boards.length,144);
const base=F.map(i=>F.map(j=>mod(i*j)));
const distinct=new Set(boards.map(c=>JSON.stringify(c)));
assert.equal(distinct.size,144);
// Complete normalized Latin search: first column and row zero; first nonzero row any permutation.
const dif=(a,b)=>new Set(F.map(j=>mod(a[j]-b[j]))).size===5;
let found=0;
function next(stack){if(stack.length===5){assert(distinct.has(JSON.stringify(stack)));found++;return;}
 for(const row of rows)if(stack.every(a=>dif(a,row)))next([...stack,row]);}
next([[0,0,0,0,0]]); assert.equal(found,144);
let dist=25, histogram={};
for(const c of boards){
 if(JSON.stringify(c)===JSON.stringify(base))continue;
 let best=0;
 for(let b=0;b<625;b++){
  let cur=b;const x=[0];for(let i=1;i<5;i++){x.push(cur%5);cur=Math.floor(cur/5);}
  let m=0;for(const j of F){
   const f=[0,0,0,0,0];for(const i of F)f[mod(base[i][j]-c[i][j]-x[i])]++;
   m+=Math.max(...f);
  } best=Math.max(best,m);
 }
 const t=25-best; dist=Math.min(dist,t);histogram[t]=(histogram[t]||0)+1;
}
assert.equal(dist,8);
function graph(k,c){
 const n=10*k,A=Array.from({length:n},()=>new Set());
 const id=(s,i,x)=>5*(s*k+i)+mod(x);
 function e(a,b){A[a].add(b);A[b].add(a);}
 for(const s of r(2))for(const i of r(k))for(const x of F)e(id(s,i,x),id(s,i,x+s+1));
 for(const i of r(k))for(const j of r(k))for(const x of F)e(id(0,i,x),id(1,j,x+c(i,j)));
 return A;
}
function check(A,d){assert.equal(A.length,d*d+1); for(let i=0;i<A.length;i++){
 assert.equal(A[i].size,d);assert(!A[i].has(i));
 for(let j=i+1;j<A.length;j++){
   assert.equal(Number(A[i].has(j))+[...A[i]].filter(x=>A[j].has(x)).length,1);
 }
}}
const cut=(A,B)=>A.reduce((n,row,i)=>n+[...row].filter(x=>x>i&&!B[i].has(x)).length,0);
const P=graph(1,()=>0),P1=graph(1,()=>1);
const H=graph(5,(i,j)=>i*j),H1=graph(5,(i,j)=>i*j+Number(i===0)),H2=graph(5,(i,j)=>[1,0,2,3,4][i]*j);
for(const A of [P,P1,H,H1,H2])check(A,A[0].size);
assert.deepEqual([cut(P,P1),cut(H,H1),cut(H,H2)],[5,25,40]);
// Every one-interface successor permutation (not just an affine phase) fails.
for(const q of perm(F).slice(1)){
 const A=H.map(s=>new Set(s));
 for(const x of F){A[x].delete(25+x);A[25+x].delete(x);}
 for(const x of F){A[x].add(25+q[x]);A[25+q[x]].add(x);}
 assert.throws(()=>check(A,7));
}
console.log({normalized:found,nonGaugeMinimum:dist,histogram,removedContacts:[5,25,40]});
function sq(s,r){return r===0?(s?Infinity:0):(r-s%r)*Math.floor(s/r)**2+(s%r)*Math.ceil(s/r)**2;}
for(const [m,minimum] of [[29,10],[56,27]]){
 const fits=r=>Array.from({length:58-m},(_,k)=>k+m).some(s=>sq(s,r)+57-s<=121);
 assert(!fits(minimum-1));assert(fits(minimum));
}
for(let len=2;len<=6;len++){
 const E=r(len).flatMap(i=>r(len).slice(i+1).map(j=>[i,j]));
 let m=0;for(let s=0;s<2**E.length;s++){
  const H=[r(len).map(()=>new Set()),r(len).map(()=>new Set())];
  E.forEach(([i,j],k)=>{const a=H[s>>k&1];a[i].add(j);a[j].add(i);});
  if(H.every(A=>A.every(a=>a.size===A[0].size)&&A.every((a,i)=>A.every((b,j)=>i===j||[...a].filter(x=>b.has(x)).length<=Number(!a.has(j)))))){
   m++;
   assert([2,5].includes(len));
  }
 }
 assert.equal(m,{2:2,3:0,4:0,5:12,6:0}[len]);
}
