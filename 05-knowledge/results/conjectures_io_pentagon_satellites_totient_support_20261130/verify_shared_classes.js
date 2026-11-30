const assert = require("node:assert/strict");

let checked = 0;
for (let a=0;a<=67;a++) for(let b=0;b<=67-a;b++)
for(let c=0;c<=67-a-b;c++) for(let d=0;d<=67-a-b-c;d++)
for(let e=0;e<=67-a-b-c-d;e++) {
  const W=a+b+c+d+e;
  if(!W) continue;
  const ab=a*b, bc=b*c, cd=c*d, de=d*e, ea=e*a;
  assert(4*(ab+bc+cd+de+ea)+5*Math.min(ab,bc,cd,de,ea)<=W*W);
  checked++;
}
assert.equal(checked,13991543);

for(const [D,clones,wantE,wantCut] of [[21,0,51075,10579],[30,0,51390,10726],[30,50,0,0]]) {
  const a=100,s=35, N=5*a+2*s+5*clones;
  const edges=[], type=Array.from({length:N},(_,i)=>i<5*a?Math.floor(i/a):i<5*a+2*s?(i-5*a)%s%5:Math.floor((i-5*a-2*s)/clones));
  const site=(i,x)=>(i%5)*a+x, sat=(t,j)=>5*a+t*s+j, clone=(t,j)=>5*a+2*s+(t%5)*clones+j;
  for(let i=0;i<5;i++) for(let x=0;x<a;x++) for(let y=0;y<a;y++)
    if(x!==y||x>=2) edges.push([site(i,x),site(i+1,y)]);
  for(let t=0;t<2;t++) for(let j=0;j<s;j++) for(let i=0;i<5;i++)
    edges.push([sat(t,j),site(i,t)]);
  for(let j=0;j<s;j++) for(let k=0;k<D;k++) edges.push([sat(0,j),sat(1,(j+k)%s)]);
  for(let i=0;i<5;i++) for(let j=0;j<clones;j++){
    for(let x=0;x<a;x++) for(const k of [i+1,i+4]) edges.push([clone(i,j),site(k,x)]);
    for(let k=0;k<clones;k++) edges.push([clone(i,j),clone(i+1,k)]);
  }
  const added = 5*clones*(2*a+clones);
  assert.equal(edges.length, clones?51390+added:wantE);
  const adj=type.map(()=>new Set());
  for(const [x,y] of edges){assert(x!==y&&!adj[x].has(y));adj[x].add(y);adj[y].add(x);}
  for(const [x,y] of edges) for(const z of adj[x]) assert(!adj[y].has(z));
  for(let k=0;k<5;k++){
    const side=i=>((type[i]-k+5)%5)%2;
    const uncut=edges.filter(([x,y])=>side(x)===side(y)).length;
    assert.equal(uncut,clones?10726+added/5:wantCut);
    assert(25*uncut<=N*N);
  }
  for(let i=0;i<5;i++) for(let t=0;t<2;t++)
    for(const k of [i+1,i+4]) assert(adj[site(i,t)].has(site(k,2)));
  for(let i=0;i<5;i++) assert(adj[sat(0,0)].has(site(i,0)));
}

function findDifferenceSet(q){
  const M=q*q+q+1, S=[0,1], used=new Set([1,M-1]);
  function recur(start){
    if(S.length===q+1)return [...S];
    for(let x=start;x<M;x++){
      const diffs=S.flatMap(y=>[x-y,M-(x-y)]);
      if(new Set(diffs).size!==diffs.length||diffs.some(d=>used.has(d))) continue;
      S.push(x); for(const d of diffs)used.add(d);
      const r=recur(x+1); if(r)return r;
      S.pop(); for(const d of diffs)used.delete(d);
    }
  }
  return recur(2);
}
for(const q of [3,5,7]){
  const M=q*q+q+1, C=findDifferenceSet(q);
  assert.equal(C.length,q+1);
  const pairs=new Map();
  for(const x of C) for(const y of C) if(x!==y){
    const d=(y-x+M)%M;assert(!pairs.has(d));pairs.set(d,[x,y]);
  }
  for(let a=1;a<=12;a++) for(let b=a+1;b<=12;b++){
    const [x]=pairs.get(b-a);
    const S=C.map(y=>((y+a-x-1+M)%M)+1).filter(y=>y>12||y===a||y===b);
    assert(S.includes(a)&&S.includes(b));
    const sums=new Set();
    for(let i=0;i<S.length;i++)for(let j=i;j<S.length;j++){
      assert(!sums.has(S[i]+S[j]));sums.add(S[i]+S[j]);
    }
  }
}
console.log({weightLists:checked,pentagonGraphs:3,sidonAnchorPairs:3*66});
