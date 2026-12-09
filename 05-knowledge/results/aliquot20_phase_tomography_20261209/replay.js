// Replay with node replay.js; finite checks are exact.
'use strict';
const assert=require('node:assert/strict');

const n=5,N=64; const arcs=[],pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){pairs.push([i,j]);if(j>i+1)arcs.push([i,j]);}
const perm=arcs.map(([a,b])=>arcs.findIndex(([c,e])=>c===4-b&&e===4-a));
const R=x=>perm.reduce((v,j,i)=>v|((x>>i&1)<<j),0);
const q=Array.from({length:N},(_,x)=>Math.min(x,63^x,R(x),63^R(x)));
const P=[];function ps(a=[]){if(a.length===5){P.push(a);return};for(let j=0;j<n;j++)if(!a.includes(j))ps([...a,j]);}ps();
const adj=(x,i,j)=>i>j?1-adj(x,j,i):((j===i+1)?1:((x>>arcs.findIndex(([u,v])=>u===i&&v===j))&1));
const t=q.map((_,x)=>Math.min(...P.flatMap(p=>{const y=pairs.reduce((u,[i,j],k)=>u|(adj(x,p[i],p[j])<<k),0);return [y,1023-y]})));
const by=a=>Object.fromEntries([...new Set(a)].sort((x,y)=>x-y).map(v=>[v,a.map((k,j)=>k===v?j:-1).filter(j=>j>=0)]));
const norm=a=>{const m=new Map();return a.map(x=>{if(!m.has(x))m.set(x,m.size);return m.get(x)});};
const count=a=>new Set(a).size;
const B=x=>(9*x-21)&63, ph=[];let x=4;for(let j=0;j<N;j++){ph.push(x);x=B(x);}
const jump=(a,x)=>Array.from({length:6},(_,i)=>a[x^(1<<i)]).sort((x,y)=>x-y).join(",");
const stable=(a,fn)=>{a=norm(a);const history=[count(a)],part=[a];while(1){const b=norm(a.map((k,x)=>k+":"+fn(a,x)));if(count(a)===count(b))return {history,part};a=b;history.push(count(a));part.push(a);}};
const histories=(a)=>Array.from({length:12},(_,j)=>count(a.map((v,k)=>Array.from({length:j+1},(_,l)=>a[(k+l)&63]).join())));
const parity=x=>{let s=0;while(x){s^=x&1;x>>=1};return s;};
const F=(a,i,k)=>a.reduce((s,v,x)=>s+(v===k?1-2*parity(x&i):0),0);
const lp=by(t),rp=by(q);
const mat=(a,invariant=a)=>Object.fromEntries(Object.entries(by(invariant)).map(([k,A])=>[k,A.map(x=>jump(a,x))]));
const freq= a=> Object.fromEntries([...new Set(a)].sort((x,y)=>x-y).map(x=>[x,a.filter(y=>y===x).length]));
const Pjoint=(a)=>stable(a,(c,x)=>jump(c,x)+"/"+c[B(x)]).history;

function rank(A){
 A=A.map(r=>r.map(BigInt));let r=0,last=1n;
 for(let c=0;c<A[0].length&&r<A.length;c++){
  const i=A.findIndex((v,j)=>j>=r&&v[c]);if(i<0)continue;
  [A[i],A[r]]=[A[r],A[i]];const pivot=A[r][c];
  for(let j=r+1;j<A.length;j++){
   const a=A[j][c];
   for(let k=c+1;k<A[0].length;k++){
    const num=pivot*A[j][k]-a*A[r][k];
    assert.equal(num%last,0n);
    A[j][k]=num/last;
   }
   A[j][c]=0n;
  }
  last=pivot;r++;
 }
 return r;
}
const j=norm(q.map((v,x)=>v+":"+t[x])), Ronly=q.map((_,x)=>Math.min(x,R(x)));
const eq=(a,b)=>a.every((v,x)=>a.every((w,y)=>(v===w)===(b[x]===b[y])));
const flipStart=stable(t,jump),flipJoint=stable(j,jump);
assert.deepEqual([count(q),count(t),count(j),count(Ronly)],[20,10,38,40]);
assert.equal(q[0],q[63]);assert.notEqual(t[0],t[63]);
assert.equal(t[0],t[3]);assert.notEqual(q[0],q[3]);
assert.deepEqual(stable(q,jump).history,[20]);assert.deepEqual(flipStart.history,[10,40]);
assert.deepEqual(flipJoint.history,[38,40]);assert(eq(flipStart.part.at(-1),Ronly));
assert.deepEqual(Pjoint(t),[10,61,64]);
assert.deepEqual(Pjoint(q),[20,57,64]);
const rr=a=>ph.map(x=>a[x]), rq=rr(q),rt=rr(t),rj=rr(j);
assert.equal(new Set(ph).size,64);
function snapshot(a,k){
 return Object.keys(by(a)).map(c=>a.map((_,l)=>+(a[(l+k)&63]===+c)));
}
function startRanks(a,M){
 const v=[]; const S=[];
 for(let k=0;k<M;k++){S.push(...snapshot(a,k));v.push(rank(S));}
 return v;
}
assert.deepEqual(startRanks(rq,4),[20,39,58,63]);
assert.deepEqual(startRanks(rt,7),[10,19,28,37,46,55,64]);
assert.equal(rank(snapshot(rq,0).concat(snapshot(rq,1),snapshot(rq,2),snapshot(rq,3),[ph.map((_,i)=>i%2?1:-1)])),64);
function fourierRanks(as){
 return [0,1,2,3,4,5,6].map(k=>{
  const rr=Array.from({length:64},(_,i)=>i).filter(x=>x.toString(2).replace(/0/g,'').length===k);
  return rank(rr.map(i=>as.flatMap(a=>Object.keys(by(a)).map(c=>F(a,i,+c)))));
 });
}
assert.deepEqual(fourierRanks([q]),[1,0,9,0,9,0,1]);
assert.deepEqual(fourierRanks([t]),[1,4,8,7,7,4,1]);
assert.deepEqual(fourierRanks([j]),[1,4,9,12,9,4,1]);
assert.deepEqual(fourierRanks([q,t]),[1,4,9,7,9,4,1]);
function forest(k){
 const A=Array.from({length:76},()=>[]);
 rj.forEach((x,i)=>{const y=38+rj[(i+k)&63];A[x].push(y);A[y].push(x);});
 const seen=new Set(),sizes=[];let maxCut=0,valid=true;
 function walk(i,p,s){
  if(s.has(i))return [];s.add(i);
  let V=[i];for(const y of A[i])if(y!==p&&!s.has(y))V=V.concat(walk(y,i,s));
  return V;
 }
 for(let i=0;i<76;i++)if(!seen.has(i)){
  const V=walk(i,-1,seen);
  const e=V.reduce((s,v)=>s+A[v].length,0)/2;
  if(e!==V.length-1){valid=false;continue;}
  sizes.push(V.length);
  for(const v of V)for(const y of A[v]){
   const a=walk(v,y,new Set()).length;
   maxCut=Math.max(maxCut,Math.min(a,V.length-a));
  }
 }
 return {k,valid,sizes,maxCut};
}
const fs=Array.from({length:64},(_,k)=>forest(k)).filter(o=>o.valid);
assert.equal(fs.length,26);
assert.deepEqual(fs.filter(o=>o.maxCut<=3).map(o=>o.k),[16,48]);
assert.deepEqual(freq(forest(16).sizes),{5:8,9:4});
assert.equal(forest(16).maxCut,3);
function pow(a,n,p){let v=1;while(n-- > 0)v=v*a%p;return v;}
const G=Array.from({length:20},(_,k)=>pow(2,k,41));
assert.equal(new Set(G).size,20);assert.equal(pow(2,20,41),1);
assert(G.every((y,i)=>pow(y,10,41)===(i%2?40:1)));
const live=new Set();let cycles=0;
for(const x of ph)for(const y of G){
 let a=x,b=y,n=0;while(!live.has(a+":"+b)){live.add(a+":"+b);a=B(a);b=2*b%41;n++;}
 if(n){assert.equal(n,320);cycles++;}
}
assert.equal(cycles,4);
console.log({edgeRanks:startRanks(rq,4),nodeRanks:startRanks(rt,7),bestJointForestOffsets:[16,48],treeSizes:freq(forest(16).sizes),noisyNodeRanks:fourierRanks([t]), CRTcycles:cycles});
