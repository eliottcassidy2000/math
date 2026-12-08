'use strict';
const assert = require('node:assert/strict');
function check(N,d,edges,expected){
  const near=Array.from({length:N},()=>new Set());
  for(const [a,b] of edges){near[a].add(b);near[b].add(a);}
  const B=Array.from({length:N},()=>Array(N).fill(0));
  const faceAtRoot=new Set();
  const parent=[-1,...Array(N-1).fill(null)];
  for(const u of near[0]) parent[u]=0;
  for(const u of near[0]) for(const v of near[u]) if(v!==0){assert.equal(parent[v],null);parent[v]=u;}
  assert(parent.every(x=>x!==null));
  let F=0;
  function dfs(p){
    if(p.length===5){
      if(p[1]>p[4]||!near[p[4]].has(p[0])) return;
      F++;for(const a of p)for(const b of p) B[a][b]++;
      if(p[0]===0){
        const nonTree=p.map((u,i)=>[u,p[(i+1)%5]]).filter(([u,v])=>parent[u]!==v&&parent[v]!==u);
        assert.equal(nonTree.length,1);const key=nonTree[0].sort((a,b)=>a-b).join(',');
        assert(!faceAtRoot.has(key));faceAtRoot.add(key);
      }
      return;
    }
    for(const j of near[p.at(-1)]) if(j>p[0]&&!p.includes(j)) dfs([...p,j]);
  }
  for(let i=0;i<N;i++){
    assert.equal(near[i].size,d);
    for(let j=i+1;j<N;j++)assert.equal([...near[i]].filter(v=>near[j].has(v)).length,near[i].has(j)?0:1);
    dfs([i]);
  }
  const b=edges.length-N+1;
  assert.equal(faceAtRoot.size,b);
  assert.equal(F,expected);
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)assert.equal(B[i][j],i===j?d*(d-1)**2/2:near[i].has(j)?(d-1)**2:d-1);
  console.log({d,N,F,treeBasis:b,rankPi2:F-b});
}
check(5,2,Array.from({length:5},(_,i)=>[i,(i+1)%5]),1);
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
check(10,3,pairs.flatMap((p,i)=>pairs.flatMap((q,j)=>i<j&&q.every(v=>!p.includes(v))?[[i,j]]:[])),12);
const e=[];
for(let m=0;m<5;m++)for(let y=0;y<5;y++){
  e.push([5*m+y,5*m+(y+1)%5],[25+5*m+y,25+5*m+(y+2)%5]);
  for(let x=0;x<5;x++) e.push([5*x+(m*x+y)%5,25+5*m+y]);
}
check(50,7,e,1260);
const expected=[1,2,6,56];
assert.deepEqual([1,...[3,5,15].map(t=>(t*t+3)/4-1)],expected);
const P=57*56**2*3250/10;assert.equal(P,58094400);assert.equal(P-(3250*57/2-3250+1),58005024);
function simplex(d,n){let x=1;for(let i=1;i<=d;i++)x=x*(n+i-1)/i;return x;}
const sums=new Set();
for(let a=0;simplex(2,a)<=61;a++)for(let b=0;simplex(3,b)<=61;b++)for(let c=0;simplex(6,c)<=61;c++)sums.add(simplex(2,a)+simplex(3,b)+simplex(6,c));
for(let v=0;v<61;v++)assert(sums.has(v)); assert(!sums.has(61)); assert(sums.has(5)); assert.equal(simplex(18,2)+simplex(36,2),56);
