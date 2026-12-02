'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const range=n=>Array.from({length:n},(_,i)=>i);
const L=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)L.push([i,j]);
let A=L.map((a,i)=>L.flatMap((b,j)=>i!==j&&a.every(x=>!b.includes(x))?[j]:[]));
const u=0,v=A[0][0];
A[u]=A[u].filter(x=>x!==v);A[v]=A[v].filter(x=>x!==u);
function cycles(k){
 const C=[];
 for(let i=0;i<10;i++){
  const a=[i];
  function rec(){
   if(a.length===k){if(a[1]<a[k-1]&&A[a[k-1]].includes(i))C.push(a.slice());return;}
   for(const x of A[a.at(-1)])if(x>i&&!a.includes(x)){a.push(x);rec();a.pop();}
  }
  rec();
 }
 return C;
}
const P=cycles(5),H=cycles(6),exposed=[];
ok(P.length===8&&H.length===6,'tile cycle counts');
for(const h of H){
 const p=range(3).map(i=>A[h[i]].filter(x=>A[h[i+3]].includes(x)));
 if(p.some(x=>x.length!==1))continue;
 const mids=p.map(x=>x[0]);
 const c=range(10).filter(i=>!h.includes(i)&&!mids.includes(i));
 ok(c.length===1&&mids.filter(x=>A[c[0]].includes(x)).length===2,'incomplete center');
 exposed.push(h);
}
ok(exposed.length===2&&exposed[0].filter(x=>exposed[1].includes(x)).length===4,'two ends of the tile');
const x=i=>'x'+i,y=i=>'y'+i,p=i=>'p'+i,t=i=>'t'+i,q=i=>'q'+i,r=i=>'r'+i;
const initial=range(3).flatMap(i=>[x(i),y(i)]),d1=[],d2=[],d3=[];
for(const i of range(3)){
 const [j,k]=range(3).filter(z=>z!==i);
 d1.push([x(j),x(k),y(j),y(k),p(j),p(k)]);
 d2.push([y(j),y(k),p(j),p(k),x(i),t(i)],[x(j),x(k),p(j),p(k),y(i),t(i)]);
 for(const [a,b] of [[j,k],[k,j]])d3.push(
  [p(a),y(b),t(i),x(i),x(a),q(i)],
  [p(a),x(b),t(i),y(i),y(a),r(i)]
 );
}
ok(new Set([initial,...d1,...d2,...d3].map(s=>s.slice().sort().join(','))).size===22,'breadth-first labels distinct');
for(let i=0;i<d3.length;i++)for(let j=i+1;j<d3.length;j++)ok(d3[i].filter(x=>d3[j].includes(x)).length<=3,'no radius-three lateral edge');
const B=[];
for(let n=36;n<=3250;n++){
 if(n>=37)B.push([96*n,48*n]); // maximum degree <=6; if no degree 5
 if(n<=38){B.push([84*n+30*(44-n),42*n+14*(44-n)]);continue;}
 B.push([84*n+12,42*n+6]);
}
ok(Math.min(...B.map(([v,w])=>Math.ceil(v/60)))===55,'Petersen gap');
ok(Math.min(...B.map(([v,w])=>Math.ceil(w/5)))===325,'deficient pentagon floor');
console.log('Tile, 22 symbolic radius-three sets, and deficit floors verified.');
