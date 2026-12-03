"use strict";
const A=require("node:assert/strict"), fs=require("node:fs"), path=require("node:path");
const input=process.argv[2]||path.join(__dirname,"../moore57_shared_edge_boards_20261128/matching_witness.txt");
const alpha="abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789";
const R=Array.from({length:57},()=>Array(57));
const N=Array.from({length:3250},()=>new Set());
const V=(b,x)=>58+56*b+x;
function edge(x,y){A.ok(x!==y&&!N[x].has(y));N[x].add(y);N[y].add(x);}
for(let b=0;b<57;b++){edge(0,b+1);for(let x=0;x<56;x++)edge(b+1,V(b,x));}
let strips=0;
for(const line of fs.readFileSync(input,"utf8").trim().split(/\r?\n/)){
 const [a,b,p]=line.trim().split(/\s+/), i=+a,j=+b;
 const f=[...p].map(x=>alpha.indexOf(x)), g=[];
 A.equal(f.length,56);A.equal(new Set(f).size,56);A.ok(f.every(x=>0<=x&&x<56));
 for(let x=0;x<56;x++){g[f[x]]=x;edge(V(i,x),V(j,f[x]));}
 R[i][j]=f;R[j][i]=g;strips++;
}
A.equal(strips,190);A.equal(N.reduce((x,y)=>x+y.size,0)/2,13889);
for(let x=0;x<3250;x++){
 const reached=new Set([x,...N[x]]);
 for(const y of N[x])for(const z of N[y])if(z!==x){A.ok(!reached.has(z));reached.add(z);}
}
const found={7:[],9:[],21:[]}; const tracked={};
let triangles=0;
for(let a=0;a<57;a++)for(let b=a+1;b<57;b++)if(R[a][b])
 for(let c=b+1;c<57;c++)if(R[b][c]&&R[c][a]){
  triangles++;const seen=new Set(),parts=[];
  for(let start=0;start<56;start++)if(!seen.has(start)){
   let s=start, seq=[], sheets=[];
   do{let x=R[a][b][s],y=R[b][c][x];seen.add(s);sheets.push(s);seq.push(V(a,s),V(b,x),V(c,y));s=R[c][a][y];}while(s!==start);
   parts.push(sheets.length);if(!found[sheets.length])continue;
   A.equal(new Set(seq).size,seq.length);
   for(let i=0;i<seq.length;i++){
    A.ok(N[seq[i]].has(seq[(i+1)%seq.length]));
    A.equal(seq.filter(v=>N[seq[i]].has(v)).length,2);
    for(const [phase,h] of [a,b,c].entries())A.equal(N[h+1].has(seq[i]),i%3===phase);
   }
   found[sheets.length].push({tri:[a,b,c],start,sheets,seq});
  }
  if((a===12&&b===31&&c===45)||(a===4&&b===44&&c===49))tracked[[a,b,c]]=parts.sort((x,y)=>x-y);
 }
A.deepEqual(tracked,{"4,44,49":[56],"12,31,45":[3,53]});A.ok(R[12][53]&&R[53][4]);
A.equal(triangles,56);A.deepEqual([7,9,21].map(k=>found[k].length),[7,9,6]);
const chosen=found[21];
A.deepEqual(chosen.map(o=>[...o.tri,o.start]),[[2,10,14,1],[2,10,14,3],[6,14,43,0],[13,22,49,8],[15,38,49,1],[16,27,51,1]]);
const occupied=new Set();
for(const {seq} of chosen)for(let i=0;i<seq.length;i++){
 const a=seq[i],b=seq[(i+1)%seq.length],k=Math.min(a,b)+":"+Math.max(a,b);
 A.ok(!occupied.has(k));occupied.add(k);
}
const overlaps=[];
for(let i=0;i<chosen.length;i++)for(let j=i+1;j<chosen.length;j++){
 const h=chosen[i].seq.filter(x=>chosen[j].seq.includes(x)).length;
 if(h)overlaps.push([i,j,h]);
}
A.deepEqual(overlaps,[[0,2,7],[1,2,7],[3,4,7]]);
console.log(JSON.stringify({triangles,cyclesInThreeLengths:[7,9,21].map(k=>found[k].length),overlaps,chosen}));
