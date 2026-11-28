"use strict";
const assert=require("node:assert/strict");
const mod=(x,n)=>(x%n+n)%n;
const A=Array.from({length:50},()=>new Set());
const p=(i,x)=>5*i+mod(x,5),q=(i,x)=>25+p(i,x);
const e=(u,v)=>{A[u].add(v);A[v].add(u);};
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(p(i,x),p(i,x+1));e(q(i,x),q(i,x+2));
 for(let k=0;k<5;k++)e(p(i,x),q(k,x+i*k));
}
let boards=0,perms=[];
function permutations(xs){if(xs.length===5){perms.push(xs);return;}
 for(let i=0;i<5;i++)if(!xs.includes(i))permutations([...xs,i]);}
permutations([]);
for(let r=0;r<50;r++){
 const H=[...A[r]],P=H.map(h=>[...A[h]].filter(x=>x!==r));
 const link=(x,j)=>{const N=P[j].filter(y=>A[x].has(y));assert.equal(N.length,1);return N[0];};
 for(let a=0;a<7;a++)for(let d=0;d<7;d++)if(a!==d)for(const x of P[a]){
  const U=H.map((_,i)=>i).filter(i=>i!==a&&i!==d);
  const X=U.map(i=>link(x,i)),Y=X.map(y=>link(y,d));
  const core=[r,H[a],x,link(x,d),H[d]], seen=new Set();
  const L=Y.map((y,i)=>X.map((z,b)=>{
   if(i===b)return i;
   const N=[...A[y]].filter(v=>A[z].has(v));assert.equal(N.length,1);
   const v=N[0],c=U.findIndex(j=>P[j].includes(v));
   assert.equal(c>=0&&c!==i&&c!==b,true);
   assert.equal(core.every(w=>v!==w&&!A[v].has(w)),true);
   assert.equal(seen.has(v),false);seen.add(v);
   return c;
  }));
  assert.equal(seen.size,20);
  for(let i=0;i<5;i++){
   assert.equal(new Set(L[i]).size,5);
   assert.equal(new Set(L.map(row=>row[i])).size,5);
  }
  assert.equal(perms.some(phi=>L.every((row,i)=>row.every((c,b)=>phi[c]===mod(2*phi[b]-phi[i],5)))),true);
  boards++;
 }
}
assert.equal(boards,12600);
function cycleType(a){const S=new Set(),ans=[];for(let x=1;x<55;x++)if(!S.has(x)){
 let n=0,j=x;while(!S.has(j)){S.add(j);n++;j=a*j%55;}ans.push(n);
}return ans.sort((a,b)=>a-b);}
assert.deepEqual(cycleType(2),[4,10,20,20]);
const unit=x=>x%5!==0&&x%11!==0;
const inv=x=>Array.from({length:55},(_,i)=>i).find(i=>mod(i*x,55)===1);
const profile=P=>P.map((a,j)=>{const b=P[(j+1)%5],c=P[(j+2)%5];return mod((a-c)*inv(b-c),55);});
assert.deepEqual(profile([0,1,2,3,4]),[2,2,2,42,52]);
let high=0,charts=0;
function walk(P){
 if(P.length===5){ const n=profile(P).filter(x=>x===2).length;high=Math.max(high,n);charts++;return;}
 for(let y=0;y<55;y++)if(P.every(x=>unit(x-y)))walk([...P,y]);
}
walk([0,1]); // affine-normalize first two positions
assert.equal(high,3);
console.log({HoffmanSingletonBoards:boards,normalizedCharts:charts,maximumForwardDoublingBoards:high,standardPentagramOrder:profile([0,2,4,1,3]),contiguousPentagramOrder:profile([0,1,2,3,4])});
