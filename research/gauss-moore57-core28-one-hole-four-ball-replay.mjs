{
const rng=n=>Array.from({length:n},(_,i)=>i);
function go(er,ec){
const V=[[5,5],[6,6],[0,ec],[er,1],...rng(25).filter(i=>i!==1).map(i=>[i/5|0,i%5])];const n=28,id=rng(n),bits=id.map(i=>1<<i),wings=[0,1,2,3],bank=id.slice(4),cap=id.map(i=>i<2?6:i<4?5:4);
const diff=(a,b)=>V[a][0]!==V[b][0]&&V[a][1]!==V[b][1];
const bad=id.map(i=>id.reduce((s,j)=>i!==j&&!diff(i,j)?s|bits[j]:s,0));
const pairs=wings.flatMap(i=>wings.filter(j=>j>i).map(j=>[i,j]));
let N=id.map(()=>0),g=id.map(()=>0),nodes=0,banktests=0,profiles=0,sol=null,hits=0, stops=0;
const bitIndex=b=>31-Math.clz32(b);
function arr(mask){const out=[];for(let x=mask;x;){const b=x&-x;x^=b;out.push(bitIndex(b));}return out;}
function add(a,b){N[a]^=bits[b];N[b]^=bits[a];g[a]++;g[b]++}
function rm(a,b){N[a]^=bits[b];N[b]^=bits[a];g[a]--;g[b]--}
function ok(a,b){if(a===b||!diff(a,b)||g[a]>=cap[a]||g[b]>=cap[b]||N[a]&bits[b]||N[a]&N[b]||N[a]&bad[b]||N[b]&bad[a])return false;
 for(let z=N[a];z;){const x=z&-z;z^=x;if(N[bitIndex(x)]&N[b])return false}return true}
let routeNodes=0,passes=0,wingPasses={};
const reach=i=>{let s=N[i];for(const j of arr(N[i]))s|=N[j];return s&~bits[i]};
function complete(R,skipped){
 routeNodes++;
 let found=null;
 for(let i=0;i<4;i++){
  let got=reach(i);
  if(got&skipped[i])return false;
  const allowance=n-1-arr(bad[i]).length-arr(N[i]).reduce((s,j)=>s+cap[j],0);
  // actual allowance = 26 - forbidden - sum of degrees of the 5 neighbors
  const spare=allowance-arr(skipped[i]).length;
  if(spare<0)return false;
  const open=((1<<n)-1)&~(bits[i]|bad[i]|got|skipped[i]);
  for(const j of arr(open)){
   const choices=arr(N[i]).filter(k=>ok(k,j));
   if(choices.length===0&&spare===0)return false;
   const n=choices.length+(spare>0?1:0);
   if(found===null||n<found.n)found={i,j,choices,spare,n};
  }
 }
 if(!found)return true;
 const {i,j,choices,spare}=found;
 for(const k of choices){add(k,j);const w=complete(R,skipped);rm(k,j);if(w)return true}
 if(spare>0){skipped[i]^=bits[j];const w=complete(R,skipped);skipped[i]^=bits[j];if(w)return true}
 return false;
}
function wingfill(allowed,t=0){
 nodes++;
 if(t===4){hits++;if(complete(allowed,[0,0,0,0])){passes++;wingPasses[allowed]=(wingPasses[allowed]||0)+1;if(!sol)sol=N.slice();}return;}
 const i=t, count=cap[i]-g[i];
 let banks=[];
 function rec(k,left,L){if(k===0){banks.push(L.slice());return}for(let z=0;z<=left.length-k;z++){const v=left[z];if(ok(i,v)){add(i,v);rec(k-1,left.slice(z+1),[...L,v]);rm(i,v);}}}
 rec(count,bank,[]);
 for(const S of banks){for(const v of S)add(i,v);wingfill(allowed,t+1);for(const v of S)rm(i,v);}
}
const X=bank.filter(i=>V[i][0]===V[i][1]);
let start=true;
for(const [a,b] of [[0,1],[2,3],...X.map(x=>[0,x])]){
 if(!ok(a,b)){start=false;break}add(a,b);
}
if(start)wingfill(0,1);
return {er,ec,start,nodes,hits,routeNodes,passes,sol};
}
const A=[];for(const er of [5,6,7])for(const ec of [5,6,7])A.push(go(er,ec));if(A.reduce((s,x)=>s+x.hits,0)!==11136||A.some(x=>x.passes))throw Error("matching check");console.log({matching:A});
}
{
const rng=n=>Array.from({length:n},(_,i)=>i);
function go(k){
const hole=k<2?1:0,er=k===0?5:7;const V=[[5,5],[6,6],[0,7],[er,hole],...rng(25).filter(i=>i!==hole).map(i=>[i/5|0,i%5])];const n=28,id=rng(n),bits=id.map(i=>1<<i),wings=[0,1,2,3],bank=id.slice(4),cap=id.map(i=>i<2?6:i<4?5:4);
const diff=(a,b)=>V[a][0]!==V[b][0]&&V[a][1]!==V[b][1];
const bad=id.map(i=>id.reduce((s,j)=>i!==j&&!diff(i,j)?s|bits[j]:s,0));
const pairs=wings.flatMap(i=>wings.filter(j=>j>i).map(j=>[i,j]));
let N=id.map(()=>0),g=id.map(()=>0),nodes=0,banktests=0,profiles=0,sol=null,hits=0, stops=0;
const bitIndex=b=>31-Math.clz32(b);
function arr(mask){const out=[];for(let x=mask;x;){const b=x&-x;x^=b;out.push(bitIndex(b));}return out;}
function add(a,b){N[a]^=bits[b];N[b]^=bits[a];g[a]++;g[b]++}
function rm(a,b){N[a]^=bits[b];N[b]^=bits[a];g[a]--;g[b]--}
function ok(a,b){if(a===b||!diff(a,b)||g[a]>=cap[a]||g[b]>=cap[b]||N[a]&bits[b]||N[a]&N[b]||N[a]&bad[b]||N[b]&bad[a])return false;
 for(let z=N[a];z;){const x=z&-z;z^=x;if(N[bitIndex(x)]&N[b])return false}return true}
let routeNodes=0,passes=0,wingPasses={};
const reach=i=>{let s=N[i];for(const j of arr(N[i]))s|=N[j];return s&~bits[i]};
function complete(R,skipped){
 routeNodes++;
 let found=null;
 for(let i=0;i<4;i++){
  let got=reach(i);
  if(got&skipped[i])return false;
  const allowance=n-1-arr(bad[i]).length-arr(N[i]).reduce((s,j)=>s+cap[j],0);
  // actual allowance = 26 - forbidden - sum of degrees of the 5 neighbors
  const spare=allowance-arr(skipped[i]).length;
  if(spare<0)return false;
  const open=((1<<n)-1)&~(bits[i]|bad[i]|got|skipped[i]);
  for(const j of arr(open)){
   const choices=arr(N[i]).filter(k=>ok(k,j));
   if(choices.length===0&&spare===0)return false;
   const n=choices.length+(spare>0?1:0);
   if(found===null||n<found.n)found={i,j,choices,spare,n};
  }
 }
 if(!found)return true;
 const {i,j,choices,spare}=found;
 for(const k of choices){add(k,j);const w=complete(R,skipped);rm(k,j);if(w)return true}
 if(spare>0){skipped[i]^=bits[j];const w=complete(R,skipped);skipped[i]^=bits[j];if(w)return true}
 return false;
}
function wingfill(allowed,t=0){
 nodes++;
 if(t===4){hits++;if(complete(allowed,[0,0,0,0])){passes++;wingPasses[allowed]=(wingPasses[allowed]||0)+1;if(!sol)sol=N.slice();}return;}
 const i=t, count=cap[i]-g[i];
 let banks=[];
 function rec(k,left,L){if(k===0){banks.push(L.slice());return}for(let z=0;z<=left.length-k;z++){const v=left[z];if(ok(i,v)){add(i,v);rec(k-1,left.slice(z+1),[...L,v]);rm(i,v);}}}
 rec(count,bank,[]);
 for(const S of banks){for(const v of S)add(i,v);wingfill(allowed,t+1);for(const v of S)rm(i,v);}
}
const X=bank.filter(i=>k<2?V[i][0]===V[i][1]:V[i][0]>0&&V[i][1]===V[i][0]-(k===3?1:0));
let start=true;
for(const [a,b] of [[0,1],...(k<2?[[1,2],[2,3]]:[[0,2],[1,3]]),...X.map(x=>[0,x])]){
 if(!ok(a,b)){start=false;break}add(a,b);
}
if(start)wingfill(0,1);
return {k,start,nodes,hits,routeNodes,passes,sol};
}
const A=[];for(let k=0;k<4;k++)A.push(go(k));if(A.reduce((s,x)=>s+x.hits,0)!==43938||A.some(x=>x.passes))throw Error("path check");console.log({paths:A});
}
