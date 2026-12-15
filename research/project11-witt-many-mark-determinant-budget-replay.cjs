const assert=require('node:assert/strict');
let tests=0;
const dot=(x,y,p)=>x.reduce((s,a,i)=>(s+a*y[i])%p,0);
const all=(p,n)=>Array.from({length:p**n},(_,a)=>Array.from({length:n},(_,i)=>Math.floor(a/p**i)%p));
const proj=(p,n)=>all(p,n).filter(v=>v.find(x=>x!==0)===1);
for(const p of [2,3,5]) for(const s of [1,2,3]){
  const normal=proj(p,s+1), values=all(p,s+1);
  const planes=normal.map(h=>values.filter(v=>dot(h,v,p)===0));
  const adj=planes.map(P=>normal.map(l=>P.some(v=>dot(l,v,p)!==0)));
  assert(adj.every(row=>row.filter(x=>!x).length===1));
  for(let omitted=-1;omitted<normal.length;omitted++){
    const factors=normal.map((l,j)=>j).filter(j=>j!==omitted);
    // Every group of at most p distinct linear forms is individually repairable.
    const groups=[];for(let k=0;k<factors.length;k+=p)groups.push(factors.slice(k,k+p));
    assert(groups.every(g=>values.some(x=>g.every(j=>dot(normal[j],x,p)!==0))));
    // Each group is a diagonal rank-|g| pencil on this same mark space.
    const good=adj.filter(row=>groups.every(g=>g.every(j=>row[j]))).length;
    assert.equal(good,omitted<0?0:1);tests++;
  }
}
console.log({tests,binaryPlane:"three individually repairable rank-two pencils; one common plane out of seven when one normal is omitted"});
