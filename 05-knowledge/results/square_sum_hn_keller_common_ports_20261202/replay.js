"use strict";
const assert=require("node:assert/strict");
const close=(x,y)=>assert(Math.abs(x-y)<1e-8);
const C=(k,x)=>{let a=1,b=x;if(k===0)return a;for(let i=1;i<k;i++)[a,b]=[b,2*x*b-a];return b;};
for(let d=2;d<=24;d++){
 const k=d-1,test=[];
 for(let j=0;j<k;j++)for(const t of [1/2,-1/2]){
  const v=Math.acos(t);
  const theta=(j*Math.PI+(j%2?Math.PI-v:v))/k;
  const x=Math.cos(theta),w=(8/5)*C(k,x);
  close(9/25+w*w,1);test.push(x);
 }
 assert.equal(new Set(test).size,2*d-2);
 assert(Math.abs(9/25+((8/5)*C(k,1))**2-1)>1);
}
const nrm=(a,b)=>(a[0]-b[0])**2+(a[1]-b[1])**2;
const O=[0,0],P=[Math.sqrt(3),0],R=[5*Math.sqrt(3)/6,Math.sqrt(33)/6];
function diamond(t){
 const a=[t[0]/2-t[1]/(2*Math.sqrt(3)),t[1]/2+t[0]/(2*Math.sqrt(3))];
 const b=[t[0]/2+t[1]/(2*Math.sqrt(3)),t[1]/2-t[0]/(2*Math.sqrt(3))];
 for(const [v,w] of [[O,a],[O,b],[t,a],[t,b],[a,b]])close(nrm(v,w),1);
 return [a,b];
}
const X=[O,P,R,...diamond(P),...diamond(R)];close(nrm(P,R),1);
let left=new Set(),right=new Set(),both=0;
const L=[[0,3],[0,4],[1,3],[1,4],[3,4],[0,5],[0,6],[2,5],[2,6],[5,6]];
for(let i=0;i<3**7;i++){
 const colors=X.map((_,j)=>Math.floor(i/3**j)%3),key=colors.slice(0,3).join("");
 const l=L.every(([v,w])=>colors[v]!==colors[w]),r=colors[1]!==colors[2];
 if(l)left.add(key);if(r)right.add(key);if(l&&r)both++;
}
assert.equal(left.size,3);assert.equal(right.size,18);assert.equal(both,0);
for(const e of [1,0])for(let v=0;v<3;v++)assert([...((e?left:right))].some(t=>t[e?1:2]===String(v)));
const a=[1,0],b=[1/2,Math.sqrt(3)/2],m=[-1/2,Math.sqrt(3)/2],S=([x,y])=>[x-2*y/Math.sqrt(3),y];
close(nrm(S(a),O),1);close(nrm(S(b),O),1);close(nrm(S(m),O),3);
console.log("Verified the sharp contact examples, spindle terminal relations, and triangular-lattice shear.");
