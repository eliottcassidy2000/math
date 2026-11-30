const assert = require('node:assert/strict');
const root = (n,m) => {
  let a = Math.floor(n**(1/m));
  while (a**m > n) --a;
  while ((a+1)**m <= n) ++a;
  return a;
};
const edges = V => V.flatMap((n,i) => V.slice(0,i)
  .filter(x => root(x+n,2)**2 === x+n).map(x => [x,n]));
const components = (V,E) => {
  const todo = new Set(V), out=[];
  while(todo.size) {
    const Q=[todo.values().next().value]; todo.delete(Q[0]);
    for (const v of Q) for(const [a,b] of E) {
      const w = a===v ? b : b===v ? a : null;
      if(todo.delete(w)) Q.push(w);
    }
    out.push(Q.sort((a,b)=>a-b));
  }
  return out.sort((a,b)=>a[0]-b[0]);
};
const seq = n => Array.from({length:n},(_,i)=>i+1);
const base=seq(12), pruned=[...base,16,17,18], full=seq(25);
assert.deepEqual(components(base,edges(base)), [[1,3,6,8,10],[2,7,9],[4,5,11,12]]);
assert.deepEqual(components(pruned,edges(pruned)), [[1,3,6,8,10,17],[2,7,9,16,18],[4,5,11,12]]);
assert.equal(edges(pruned).length,12);
assert.equal(edges(full).length,32);
assert.equal(components(full,edges(full)).length,1);
assert.deepEqual(edges(full).filter(([a,b])=>b-a===1), [[4,5],[12,13],[24,25]]);
for (const m of [2,3,4]) {
  for (let k=0;k<=7;++k) {
    let a=0;
    while (2*(a+1)**m <= (a+k+2)**m) ++a;
    const L=Math.min((a+1)**m-1, Math.floor((a+k+1)**m/2));
    const hits=seq((a+2)**m).filter(n=>root(2*n-1,m)-root(n,m)<=k);
    assert.equal(hits.at(-1), L);
  }
}
const c=x=>((x+2)%5+5)%5-2;
const table=seq(4).map(h=>[0,1,2,3,4].map(j=>[-2,-1,0,1,2].reduce((s,t)=>s+t*c(h*t+j),0)));
assert.deepEqual(table, [[10,0,-5,-5,0],[0,-5,5,5,-5],[0,5,-5,-5,5],[-10,0,5,5,0]]);
for(const h of seq(4)) assert.ok(!table[h-1].some(d=>(d-5*h)%25===0));
const all=(1<<24)-1;
let C=[0];
for(const g of [...Array.from({length:11},(_,j)=>7973<<j),all]) C=C.concat(C.map(x=>x^g));
const wt=x=>x.toString(2).replace(/0/g,"").length;
const freq={};
for (const w of C) freq[wt(w)]=(freq[wt(w)]??0)+1;
assert.deepEqual(freq,{0:1,8:759,12:2576,16:759,24:1});
const D=C.find(x=>wt(x)===12), Dc=D^all;
const W=new Set(), masks=[];
for(const o of C) if(wt(o)===8 && wt(o&D)===4){
  W.add(o&Dc); masks.push(o&D);
}
assert.equal(masks.length,495);
assert.equal(new Set(masks).size,495);
assert.equal(W.size,495);
const A=masks[0], B=C.find(o=>wt(o)===8 && (o&D)===A)&Dc;
const small=Array.from({length:8},(_,j)=> (j&1?D:0) ^ (j&2?Dc:0) ^ (j&4?A|B:0));
assert.ok(small.every(x=>C.includes(x)));
assert.deepEqual(small.map(wt).sort((a,b)=>a-b),[0,8,12,12,12,12,16,24]);
const prime = n => n>=2 && seq(Math.floor(Math.sqrt(n))).slice(1).every(k=>n%k!==0);
const shape=n=>{
  const t=[]; for(let p=2;p<=n;p++) if (n%p===0){
    let e=0; while(n%p===0) {n/=p;e++}
    t.push(e);
  }
  return t.sort((a,b)=>a-b).join(",");
};
const sqfree=n=>seq(Math.floor(Math.sqrt(n))).slice(1).every(d=>n%(d*d)!==0);
for(const n of seq(400).slice(1)) {
  const ds=seq(n).slice(1).filter(d=>n%d===0);
  assert.equal(ds.length===ds.filter(prime).length+ds.filter(sqfree).length,["2","1,2"].includes(shape(n)));
  const pairs=seq(Math.floor(Math.sqrt(n))).filter(d=>d*d<n && n%d===0);
  const ws = [];
  for(let a=1; a<n; ++a) if(root(a*a+4*n,2)**2===a*a+4*n) ws.push(a*a);
  assert.deepEqual(ws, pairs.map(d=>(n/d-d)**2).reverse());
}
console.log('All exact checks passed.');
