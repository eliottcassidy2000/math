"use strict";
const assert=require("node:assert/strict");
function H(A){
 const n=A.length,m=1<<n,F=new Uint32Array(m*n);
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let k=1;k<m;k++)for(let v=0;v<n;v++)if(F[k*n+v]){
  let B=A[v]&~k;while(B){let x=B&-B;B^=x;F[(k|x)*n+31-Math.clz32(x)]+=F[k*n+v];}
 }
 return F.slice((m-1)*n,m*n).reduce((s,x)=>s+x,0);
}
const a=[32,9,3,5,15,30],b=[32,41,3,5,15,28];
assert.equal(H(a),27);assert.equal(H(b),29);
assert.deepEqual(a.map((u,i)=>u^b[i]),[0,32,0,0,0,2]);
const d=57,h=29,k=28;
assert.equal(k*(d+1-k),840);
assert.equal(29*29,841);
assert.equal(Math.min(...Array.from({length:k},(_,i)=>4*(i+1)*(h-i-1))),112);
assert.equal(15**2+112**2,113**2);
assert.equal(15*112/2,840);
assert.equal([1,2,4,7,14].reduce((a,b)=>a+b),28);
const mod=x=>(x%5+5)%5;
function arc(a,b){
 if(a===b)return false;if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor((a%25)/5),j=Math.floor((b%25)/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return mod(y-x-i*j)===0;
 return i===j&&(a<25?[1,4]:[2,3]).includes(mod(y-x));
}
const G=Array.from({length:50},(_,i)=>Array.from({length:50},(_,j)=>arc(i,j)));
const N=G.map(r=>r.flatMap((x,i)=>x?[i]:[]));
const counts=new Uint8Array(50),sel=[],hist={}, first={};
function dfs(start){
 if(sel.length===6){
  const choices=[];
  for(let i=0;i<50;i++)if(!sel.includes(i)&&counts[i]===0&&N[i].every(j=>counts[j]<2))choices.push(i);
  assert(choices.length<=2);
  let s=String(choices.length);
  if(choices.length===2){
   const [x,y]=choices,F=N[x].filter(v=>G[y][v]);
   if(G[x][y])s+=" adjacent";
   else if(counts[F[0]]===1)s+=" one shared private";
   else {assert.equal(counts[F[0]],0);s+=" complementary remote";}
  }
  hist[s]=(hist[s]||0)+1;first[s]??=[...sel,...choices];
  return;
 }
 for(let i=start;i<50;i++)if(counts[i]===0&&N[i].every(j=>counts[j]<2)){
  sel.push(i);for(let v of N[i])counts[v]++;
  dfs(i+1);sel.pop();for(let v of N[i])counts[v]--;
 }
}
dfs(0);
assert.deepEqual(hist,{"2 complementary remote":21000});
console.log({ham:[27,29],HoffmanSingletonCaps:hist,first});
