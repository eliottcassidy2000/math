"use strict";
const assert = require("node:assert/strict");
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], M=[33,18,12];
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
const ps=perm([0,1,2,3]);
function arc(t,i,j){return i<j?1-((t>>E.findIndex(e=>e[0]===i&&e[1]===j))&1):1-arc(t,j,i)}
const type=t=>Math.min(...ps.map(a=>E.reduce((s,[i,j],k)=>s+((1-arc(t,a[i],a[j]))<<k),0)));
const H=t=>ps.filter(a=>a.slice(1).every((j,k)=>arc(t,a[k],j))).length;
const seen=new Set, out={};
for(let t=0;t<64;t++){if(seen.has(t))continue;
 const l=[t,...M.map(m=>t^63^m)];l.forEach(x=>seen.add(x));
 const key=l.map(type).sort((a,b)=>a-b).join(), counts=l.map(H).sort().join();
 const k=key+':'+counts;
 out[k]=(out[k]||0)+1;
}
assert.deepEqual(out,{"0,0,4,4:1,1,5,5":12,"2,2,2,2:3,3,3,3":2,"5,5,5,5:3,3,3,3":2});
const T=(n,e)=>n%2?(3*n+e)/2:n/2;
for(let n=1;n<=1024;n++){
 const [a,b,c]=[n%2,T(n,-1)%2,T(n,1)%2];
 assert.equal(a^b^c,0);
 assert.equal(''+a+b+c,["000","110","011","101"][n%4]);
 for(const e of [-1,1]) assert.equal((T(n+4,e)-T(n,e))%4,2);
}
for(const [start,e,word] of [[1,1,"12"],[1,-1,"1"],[5,-1,"132"],[17,-1,"11132113002"]]){
 let n=start,w=""; do{w+=n%4;n=T(n,e);assert.ok(w.length<=word.length)}while(n!==start);
 assert.equal(w,word);
}
console.log(out);
