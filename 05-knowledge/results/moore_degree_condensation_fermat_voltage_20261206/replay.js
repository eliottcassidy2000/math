'use strict';
const assert=require('node:assert/strict');
const range=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
const adj=range(50).map(()=>range(50).map(()=>0));
function add(u,v){adj[u][v]=adj[v][u]=1;}
for(let s=0;s<2;s++)for(const i of range(5))for(const j of range(5))
 add(25*s+5*i+j,25*s+5*i+mod(j+s+1,5));
for(const i of range(5))for(const k of range(5))for(const j of range(5))
 add(5*i+j,25+5*k+mod(j+i*k,5));
for(const u of range(50))for(const v of range(50))assert.equal(adj[u].reduce((n,x,k)=>n+x*adj[k][v],adj[u][v]),u===v?7:1);
const nei=range(50).filter(v=>adj[0][v]),image=range(50).map(()=>-1),used=new Set();
function assign(u,v){image[u]=v;used.add(v);}
assign(0,0);nei.forEach((x,i)=>assign(x,nei[(i+1)%7]));
function extend(){
 let u=-1,opts=null;
 for(const i of range(50).filter(i=>image[i]<0)){
  const z=range(50).filter(v=>!used.has(v)&&image.every((w,j)=>w<0||adj[i][j]===adj[v][w]));
  if(!z.length)return false;if(opts===null||z.length<opts.length){u=i;opts=z;}
 }
 if(u<0)return true;
 for(const v of opts){assign(u,v);if(extend())return true;image[u]=-1;used.delete(v);}
 return false;
}
assert(extend());
const orb=[],seen=new Set();
for(const i of range(50))if(!seen.has(i)){const O=[];let v=i;do{O.push(v);seen.add(v);v=image[v];}while(v!==i);orb.push(O);}
assert.deepEqual(orb.map(x=>x.length),[1,7,7,7,7,7,7,7]);
const M=orb.map(O=>orb.map(P=>P.reduce((z,v)=>z+adj[O[0]][v],0)));
console.log('automorphism',image);
console.log('quotient',M);
console.log('cyclic step',orb.map(O=>O.length===1?0:range(4).filter(i=>adj[O[0]][O[i]])));
function shapes(p){
 const h=(p-1)>>1, D=t=>Math.min(mod(t,p),mod(-t,p));
 const full=((1<<(h+1))-1)^7, masks=new Map();
 for(let s=1;s<(1<<p);s+=2){
  const L=range(p).filter(i=>s>>i&1);if(L.length<2)continue;
  let bit=0,ok=true;
  for(let i=0;i<L.length&&ok;i++)for(let j=i+1;j<L.length;j++){const k=D(L[i]-L[j]),b=1<<k;if(k<3||(bit&b)){ok=false;break;}bit|=b;}
  if(ok)masks.set(bit,L.length);
 }
 let types=new Set();
 function search(M,L){if(!M){types.add(L.sort((a,b)=>a-b).join('+'));return;}let a=M&-M;
 for(const [b,k] of masks)if((a&b)&&(b&M)===b)search(M^b,[...L,k]);}
 search(full,[]);return [...types].sort();
}
const ss=[7,11,13,19].map(p=>[p,shapes(p)]);assert.deepEqual(ss,[[7,["2"]],[11,["2+2+2"]],[13,["2+2+2+2","2+3"]],[19,["2+2+2+2+2+2+2","2+2+2+2+3","2+3+3","2+4"]]]);
console.log('shapes',ss);
function sumsets(gaps){
  let S=new Set([0]);
  for(const g of gaps)S=new Set([...S,...[...S].map(x=>mod(x+g,7))]);
  return S.size;
}
for(const m of [3,4]){
 function check(gs){if(gs.length===m){if(gs.every((g,i)=>g!==gs[(i+1)%m]))assert.equal(sumsets(gs),7);return;}
 for(let j=1;j<=3;j++)check([...gs,j]);}
 check([]);
}
assert.equal(M.flat().filter(x=>x===3).length,2);
for(const O of [4,5,7])assert.equal(M[O][6],2);

