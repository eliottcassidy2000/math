const assert=require("node:assert/strict"), F=[0,1,2,3,4],mod=(x,m=5)=>(x%m+m)%m;
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]]}
const P=perms(F), hold=[0,0,0,0], all=[0,0,0,0], min=Array(4).fill(Infinity);
const stack=[];
function rec(){
 if(stack.length===5){
  let allowed=0;
  for(const t of [2,3,4]){
   const pairs=new Set();F.forEach(x=>F.forEach(y=>pairs.add(5*stack[x][y]+mod(x+t*y))));
   if(pairs.size!==25)break; allowed++;
  }
  const dist=F.reduce((s,x)=>s+F.filter(y=>stack[x][y]!==mod(x+y)).length,0);
  for(let i=0;i<=allowed;i++){
   all[i]++;if(stack[0][0]===0)hold[i]++;
   if(dist)min[i]=Math.min(min[i],dist);
  }
  return;
 }
 for(const p of P)if(stack.every(q=>q.every((y,i)=>p[i]!==y))){stack.push(p);rec();stack.pop();}
}
rec();
console.log({all,hold,min});
assert.deepEqual(all,[161280,360,240,120]);
assert.deepEqual(hold,[32256,72,48,24]);
assert.equal(P.filter(h=>F.every(x=>F.every(z=>mod(h.indexOf(z)-x)===h.indexOf(mod(z-x))))).length,5);
const Q=Array.from({length:21},(_,i)=>i), U=Array.from({length:105},(_,i)=>i);
const coord=u=>[Math.floor(u/5),u%5], pair=(a,b)=>5*mod(a,21)+mod(b);
const c=(i,j)=>i&&j?0:mod(2*i+3*j);
const L=(u,v)=>{const [i,x]=coord(u),[j,y]=coord(v);return pair(i+j,x+y+c(i,j))};
const R=(u,v)=>{const [i,x]=coord(u),[k,z]=coord(v);return pair(k-i,z-x-c(i,mod(k-i,21)))};
const M=(t,u,v)=>{const [i,x]=coord(u),[j,y]=coord(v);return pair(i+2*j,x+t*y)};
const N=(t,u,v)=>{const [i,x]=coord(u),[k,z]=coord(v);return pair(k+i,z+t*x)};
for(const u of U)for(const v of U)assert.equal(R(u,L(u,v)),v);
for(const t of [2,3,4]) assert.equal(new Set(U.flatMap(u=>U.map(v=>105*L(u,v)+M(t,u,v)))).size,105**2);
for(const t of [0,1,2,3].slice(1)) assert.equal(new Set(U.flatMap(u=>U.map(v=>105*R(u,v)+N(t,u,v)))).size,105**2);
assert.equal(U.flatMap(u=>U.map(v=>[u,v])).filter(([u,v])=>!(u>=5&&v>=5)&&!(u===0&&v===0)).length,1024);
console.log("Order-105 exact fringe and reciprocal probes passed");