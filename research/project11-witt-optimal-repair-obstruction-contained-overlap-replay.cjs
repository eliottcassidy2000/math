const assert=require('node:assert/strict');
function add(S,x){return [...new Set(S.concat(S.map(y=>x^y)))].sort((a,b)=>a-b);}
function subspaces(n,k){
 let sets=[[0]];
 for(let j=0;j<k;j++){
  const acc=new Map();
  for(const S of sets) for(let x=1;x<1<<n;x++)if(!S.includes(x)){
    const T=add(S,x);acc.set(T.join(','),T);
  }
  sets=[...acc.values()];
 }
 return sets;
}
const base=[[1,2],[1,4],[1,6]];
for(const k of [2,3]){
 const N=3+k-1, Q=1<<(k-1), tests=subspaces(N,k);
 const lifts=base.map(([a,b])=>Array.from({length:Q*Q},(_,t)=>{
  const x=a|((t%Q)<<3),y=b|((t>>>(k-1))<<3);return [x,y,x^y];
 }));
 let caps=0,all=0;
 for(const X of lifts[0]) for(const Y of lifts[1]) for(const Z of lifts[2]){
  const points=new Set([...X,...Y,...Z]);all++;
  const hit=tests.every(S=>S.some(x=>points.has(x)));
  const graph=[...points].reduce(add,[0]).length===8;
  assert.equal(hit,graph);
  if(hit)caps++;
 }
 assert.equal(caps,Q**3);
 console.log({ambient:N,lifts:all,blockingLifts:caps,kSpaces:tests.length});
}
