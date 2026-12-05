// node replay.js
const assert=require('node:assert/strict');

function graph(n){return Array.from({length:n+1},(_,v)=>{
 const out=[];if(!v)return out;
 for(let z=Math.ceil(Math.sqrt(v+1));z*z<=n+v;z++){let k=z*z-v;if(k!==v)out.push(k)}
 return out;
})}
function bfs(g,t,h){const q=[t],pa=new Map([[t,0]]);for(let j=0;j<q.length;j++){
 const v=q[j];if(v===h){let s=[];for(let v=h;v;v=pa.get(v))s.unshift(v);return s}
 for(const w of g[v])if(!pa.has(w)){pa.set(w,v);q.push(w)}
 }return null;
}
function short(d){
 const t=d*d-1,h=t+2,N=8*d*d+1;let F=null,G=null;
 for(let n=h;n<=N;n++){
  let g=graph(n);
  if(!F){let p=bfs(g,t,h);if(p)F={n,p}}
  if(!G){
   for(const x of g[t])for(const y of g[h])if(g[x].includes(y)&&!G)G={n,p:[t,x,y,h],s:[t+x,x+y,y+h]};
  }
  if(G&&F)break
 }
 return {d,t,h,atBirth:bfs(graph(h),t,h),first:F,three:G};
}

const cases=[[[3,33,31,5,44,20,16,9,27,37,12,13,36,28,8,17,32,4,45,19,30,34,2,23,41,40,24,1,15,21,43,6,10,26,38,11,25,39,42,22,14,35,29,7,18,46],[3,33,31,5]],[[15,1,8,17,32,4,21,28,36,13,12,24,25,11,5,20,16,9,27,22,3,33,31,18,7,29,35,14,2,23,26,10,6,19,30,34],[15,1,8,17]],[[63,1,35,65,56,8,28,53,47,17,32,49,51,30,34,15,21,43,38,11,25,24,57,64,36,13,12,37,44,5,4,45,19,62,59,41,40,60,61,20,29,52,48,16,33,31,50,14,2,23,26,55,9,7,18,46,54,27,22,3,6,10,39,42,58],[63,1,35,65]]];
for(const [cycle,p] of cases){
 assert.deepEqual(cycle.slice(0,4),p);
 assert.deepEqual([...cycle].sort((a,b)=>a-b),Array.from({length:cycle.length},(_,i)=>i+1));
 const g=graph(cycle.length);for(let i=0;i<cycle.length;i++)assert(g[cycle[i]].includes(cycle[(i+1)%cycle.length]));
}
assert.equal(bfs(graph(12),3,5),null);
assert.deepEqual(short(2).first,{n:13,p:[3,13,12,4,5]});
for(let r=2;r<=8;r++){
 const d=2**r,h=d*d+1,t=h-2,m=(3*d/4)**2-1,g=graph(h);
 assert(!g[t].includes(h)&&!g[t].some(u=>g[h].includes(u)));
 assert.deepEqual(g[1].filter(u=>g[h].includes(u)),[m]);
}
const {clique,color}={"n":29,"k":6,"total":24,"clique":[[2,4],[3,5],[9,11],[12,14],[20,22],[27,29]],"color":[[[3,5],[5,7],[26,28]],[[2,4],[4,6],[6,8],[25,27]],[[9,11],[11,13],[13,15],[15,17]],[[8,10],[10,12],[12,14],[14,16],[16,18]],[[18,20],[19,21],[20,22],[22,24],[24,26]],[[21,23],[23,25],[27,29]]]},g=graph(29);
const defect=Array.from({length:27},(_,i)=>[i+1,i+3]).filter(([i,j])=>!g[i].includes(j));
const clash=(A,B)=>A.some(x=>B.some(y=>x!==y&&(g[x].includes(y)||g[x].some(z=>g[y].includes(z)))));
assert.equal(defect.length,24);
assert.deepEqual(color.flat().map(v=>v.join(',')).sort(),defect.map(v=>v.join(',')).sort());
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)assert(clash(clique[i],clique[j]));
for(const b of color)for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)assert(!clash(b[i],b[j]));
function hp(k,back){
 const n=k+2;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&(i<j)!==(Math.min(i,j)===0&&back.includes(Math.max(i,j)))));
 const D=Array.from({length:1<<n},()=>new Uint32Array(n));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let p=1;p<D.length;p++)for(let i=0;i<n;i++)if(D[p][i])for(let j=0;j<n;j++)if(!(p>>j&1)&&A[i][j])D[p|1<<j][j]+=D[p][i];
 return D.at(-1).reduce((a,b)=>a+b);
}
for(let r=2;r<=6;r++){
 let k=2*r,h=(1<<k)+1,d=1<<r;
 assert.deepEqual([[k+1],[k+1,r],[k+1,r+1],[k+1,r,r+1]].map(b=>hp(k,b)),[h,h-d/2,h+d/2,h-2]);
}
console.log('Verified the marked spanning cycles, the exterior-midpoint conflict data, and the dyadic flip counts.');
