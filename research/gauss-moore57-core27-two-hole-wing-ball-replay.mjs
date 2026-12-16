const rng=n=>Array.from({length:n},(_,i)=>i);
function go(h,er,ec){
const holes=h?[[0,0],[1,1]]:[[0,0],[0,1]];
const Q=rng(25).map(i=>[i/5|0,i%5]).filter(([r,c])=>!holes.some(([x,y])=>r===x&&c===y));
const V=holes.map(([r],i)=>[r,5+(ec?0:i)]).concat(holes.map(([,c],i)=>[5+(er?0:i),c]),Q);
if(new Set(V.map(String)).size!==27)return null;
const n=27, id=rng(n), bits=id.map(i=>1<<i), wings=[0,1,2,3],bank=id.slice(4), cap=id.map(i=>i<4?5:4);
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
  const allowance=26-arr(bad[i]).length-arr(N[i]).reduce((s,j)=>s+cap[j],0);
  // actual allowance = 26 - forbidden - sum of degrees of the 5 neighbors
  const spare=allowance-arr(skipped[i]).length;
  if(spare<0)return false;
  const open=((1<<27)-1)&~(bits[i]|bad[i]|got|skipped[i]);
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
 const i=t, count=5-g[i];
 let banks=[];
 function rec(k,left,L){if(k===0){banks.push(L.slice());return}for(let z=0;z<=left.length-k;z++){const v=left[z];if(ok(i,v)){add(i,v);rec(k-1,left.slice(z+1),[...L,v]);rm(i,v);}}}
 rec(count,bank,[]);
 for(const S of banks){for(const v of S)add(i,v);wingfill(allowed,t+1);for(const v of S)rm(i,v);}
}
for(let m=0;m<64;m++){
 N=id.map(()=>0);g=id.map(()=>0);let valid=true;
 for(let j=0;j<6;j++)if(m>>j&1){const [a,b]=pairs[j];if(!ok(a,b)){valid=false;break}add(a,b);}
 if(!valid||wings.some(i=>g[i]<1||g[i]>2||!arr(N[i]).some(j=>(i<2)!==(j<2))||g[i]+arr(bad[i]).length>6))continue;
 profiles++;wingfill(m);
}
return {h,er,ec,profiles,nodes,hits,routeNodes,passes,wingPasses,sol};
}
const out=[];
for(const h of [false,true])for(const er of [false,true])for(const ec of [false,true]){const q=go(h,er,ec);if(q)out.push(q)}
if(out.length!==6||out.some(x=>x.passes!==0))throw Error("a layout survives");
if(out.map(x=>x.hits).join()!=="17856,6624,74592,24228,24228,11376")throw Error("layout census mismatch");
console.log(JSON.stringify(out,null,2));