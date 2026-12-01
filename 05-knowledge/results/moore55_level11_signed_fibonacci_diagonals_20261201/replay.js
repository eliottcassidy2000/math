"use strict";
const assert=require("node:assert/strict");
const F=[0n,1n];
while(F.length<=101)F.push(F.at(-1)+F.at(-2));
const G=i=>i%2?F[i]:-F[i];
const O=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const add=([a,b],[c,d])=>[a+c,b+d];
function pow(x,k){let y=[1n,0n];for(let i=0;i<k;i++)y=O(y,x);return y;}
assert.deepEqual(O([0n,1n],[-6n,7n]),[7n,1n]);
assert.deepEqual(O([0n,1n],O([-1n,2n],[4n,-1n])),[7n,1n]);
const norm=([a,b])=>a*a+a*b-b*b;
assert.equal(norm([7n,1n]),55n);assert.equal(norm([-6n,7n]),-55n);
const lift=(indices)=>indices.reduce((v,i)=>add(v,pow([-1n,1n],i)),[0n,0n]);
const split=ix=>ix.reduce((a,i)=>(a[i%3]+=G(i),a),[0n,0n,0n]);
assert.deepEqual(lift([10]),[89n,-55n]);assert.deepEqual(lift([1,3,5,7,9]),[-88n,55n]);
assert.deepEqual(split([10]),[0n,-55n,0n]);assert.deepEqual(split([1,3,5,7,9]),[36n,14n,5n]);
assert.deepEqual(split([8]),[0n,0n,-21n]);assert.deepEqual(split([1,3,5,7]),[2n,14n,5n]);
for(let m=1;m<=50;m++){
  const p=Array.from({length:m},(_,j)=>2*j+1);
  assert.equal(p.reduce((a,i)=>a+G(i),0n),F[2*m]);
  assert.deepEqual(add(lift(p),lift([2*m])),[1n,0n]);
}
for(let n=1;n<=16;n++){
  const v=new Set();
  for(let w=0;w<(1<<n);w++)if(!(w&(w<<1))){
    let s=0n;for(let i=1;i<=n;i++)if(w>>(i-1)&1)s+=G(i);
    assert(!v.has(s));v.add(s);
  }
  const lo=1n-F[n%2?n:n+1],hi=F[n%2?n+1:n];
  assert.equal(BigInt(v.size),hi-lo+1n);
  for(let x=lo;x<=hi;x++)assert(v.has(x));
}
const Q=([x,y])=>x*x+x*y+3*y*y;
const M=([x,y])=>[-x-6*y,2*x+y];
const Mi=([x,y])=>[(x+6*y)/11,(-2*x-y)/11];
const points=Array.from({length:606},()=>[]);
for(let x=-30;x<=30;x++)for(let y=-20;y<=20;y++){const t=Q([x,y]);if(t<points.length)points[t].push([x,y]);}
const shell=N=>Array.from({length:N+1},(_,i)=>points[i].flatMap(u=>points[N-i].map(v=>[u,v]))).flat();
for(let i=0;i<=55;i++){
  const p=shell(i),q=shell(11*i);
  const enc=([u,v])=>u.concat(v).join(",");
  assert.deepEqual(p.map(([u,v])=>enc([M(u),M(v)])).sort(),q.map(enc).sort());
  for(const [u,v] of q)assert([u,v].every(z=>Mi(z).every(Number.isInteger)));
}
for(const [n,a] of [[1,[[0,1,4]]],[3,[[0,3,8]]],[21,[[1,20,16],[5,16,16],[9,12,48]]],[55,[[0,55,8],[11,44,8]]]]){
  const b=[];for(let i=0;2*i<=n;i++){const c=points[i].length*points[n-i].length*(2*i===n?1:2);if(c)b.push([i,n-i,c]);}
  assert.deepEqual(a,b);assert.equal(b.reduce((s,x)=>s+x[2],0),shell(n).length);
}
function traceTable(d){
  const t=Math.sqrt(4*d-3);
  const a=d*d/2+d*(d-2)/(2*t), b=d*d-a;
  return [a,b];
}
assert.deepEqual([2,3,7,57].map(traceTable),[[2,2],[5,4],[28,21],[1729,1520]]);
const mod=(x,p)=>(x%p+p)%p;
function walkTable(d,p){
  let a=[1,0,0], out=[];
  for(let k=0;k<100;k++){
    out.push([mod(a[0]+a[2],p),mod(a[1]+a[2],p),a[2]]);
    a=[mod(a[1]*(d-1),p),mod(a[0]-a[1],p),mod(a[1]+d*a[2],p)];
  }
  return out;
}
assert.deepEqual(walkTable(57,11),walkTable(2,11));
assert.equal(walkTable(57,121)[2][0]-walkTable(2,121)[2][0],55);
for (const [p,fi,he] of [[2,[],[]],[3,[],[0,2]],[11,[4,8],[5]]]){
 const x=Array.from({length:p},(_,i)=>i);
 assert.deepEqual(x.filter(i=>mod(i*i-i-1,p)===0),fi);
 assert.deepEqual(x.filter(i=>mod(i*i+i+3,p)===0),he);
}
console.log("Verified norm twins, signed diagonal lifts, shell bijections, and Moore trace/walk signatures.");

