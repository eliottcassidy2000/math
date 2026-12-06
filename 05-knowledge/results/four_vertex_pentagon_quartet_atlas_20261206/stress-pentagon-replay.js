"use strict";
const assert=(x)=>{if(!x)throw Error("assertion failed")};
const P=["1234","2341","2413","3412","4123"], id=[1,2,3,4];
const key=(a,b)=>[a,b].sort().join("");
const arrow=(a,b)=>key(a,b)==="14"?a>b:a<b;
function frame(p){
  assert([...p].slice(1).every((b,i)=>arrow(p[i],b)));
  return [[0,2],[0,3],[1,3]].map(([i,j])=>+!arrow(p[i],p[j])).join("");
}
assert(P.map(frame).join(",")==="010,011,101,111,110");
const d=(a,b)=>[...a].some(v=>a.replace(v,"")===b.replace(v,""));
const blue=(a,b)=>[a,b].sort().join(",")==="1234,2413";
const transport=(a,b)=>d(a,b)?[...a].map(v=>1+b.indexOf(v)):blue(a,b)?id:null;
const then=(p,q)=>p.map(i=>q[i-1]), same=(a,b)=>""+a===""+b;
const cycles=[];
for(const a of P)for(const b of P)for(const c of P){
  const L=[P[0],P[2],a,b,c,P[0]];
  if(new Set(L.slice(0,-1)).size===5&&L.slice(1).every((x,i)=>transport(L[i],x)))cycles.push(L);
}
assert(cycles.length===2);
for(const L of cycles){
 const h=L.slice(1).reduce((p,b,i)=>then(p,transport(L[i],b)),id);
 assert(same(h,[2,4,1,3]));
 assert(same(then(then(h,h),then(h,h)),id));
 assert(!same(then(h,h),id));
}
const seen=new Set(["1234:1"]), todo=[["1234",1]];
while(todo.length){const [w,i]=todo.pop();for(const v of P){if(w===v)continue;const t=transport(w,v);if(!t)continue;const j=t[i-1];if(!seen.has(v+":"+j)){seen.add(v+":"+j);todo.push([v,j]);}}}
assert(seen.size===20);
const diffs=["13","14","24"], parity=["123","124","134","234"].map(s=>diffs.filter(e=>[...e].every(x=>s.includes(x))).length%2);
assert(same(parity,[1,0,0,1]));
const actualCuts=new Set();for(let mask=0;mask<8;mask++){
  const sign=x=>x===4?0:(mask>>(x-1))&1;
  const e=[];for(let i=1;i<=4;i++)for(let j=i+1;j<=4;j++)if(sign(i)!==sign(j))e.push(""+i+j);
  actualCuts.add(e.join(","));
}
assert(actualCuts.size===8&&!actualCuts.has(diffs.join(",")));
if(typeof console!=="undefined")console.log("two pentagons, same four-cycle, connected 20-state lift, blue not a cut");

function fromSites(z,sign){
 const q=z.map(([x,y])=>[x*x-y*y,2*x*y]);
 return [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]].map(([i,j])=>
   Math.sign((q[i][0]*q[j][1]-q[i][1]*q[j][0])*sign[i]*sign[j]));
}
const sites=y=>[[8,-4],[4,0],[8,y],[4,12]], pos=[1,1,1,1];
assert(same(fromSites(sites(4),pos),[1,1,-1,1,1,1]));
assert(same(fromSites(sites(-1),pos),[1,1,-1,-1,1,1]));
for(let y=-1;y<=4;y++){const a=fromSites(sites(y),pos);assert(same(a,[1,1,-1,Math.sign(y),1,1]));}
const amp=sites(-1).map(([x,y])=>-229*16+202*4*x+106*4*y-24*(x*x+y*y));
assert(same(amp,[-816,-816,816,816]));
assert(same(fromSites(sites(-1),amp),[1,-1,1,1,-1,1]));
