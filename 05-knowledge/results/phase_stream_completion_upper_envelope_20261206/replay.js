'use strict';
const gamma=[14.134725142,21.022039639,25.01085758,30.424876126,32.935061588,37.586178159,40.918719012,43.327073281,48.005150881,49.773832478,52.970321478,56.446247697,59.347044003,60.831778525,65.112544048,67.079810529,69.546401711,72.067157674,75.704690699,77.144840069,79.33737502,82.910380854,84.735492981,87.425274613];
function theta(t){
 const b=t/2,a=32.25,r=Math.hypot(a,b),v=Math.atan2(b,a);
 let l=(a-.5)*v+b*(Math.log(r)-1-Math.log(Math.PI));
 for(const [p,c] of [[1,1/12],[3,-1/360],[5,1/1260]])l+=c*Math.sin(-p*v)/r**p;
 for(let j=0;j<32;j++)l-=Math.atan2(b,j+.25);
 return l;
}
const angles=gamma.map(t=>-4*theta(t));
const sums=a=>a.reduce(([x,y],t)=>[x+Math.cos(t),y+Math.sin(t)],[0,0]);
const [x,y]=sums(angles.filter((_,j)=>j%2===0));
const [X,Y]=sums(angles); // holdouts, not inputs to the first bound
console.log({sampleReal:x,sampleImag:y,capReal:(12+x)/24,capModulus:(12+Math.hypot(x,y))/24,holdoutReal:X/24,holdoutModulus:Math.hypot(X,Y)/24});
const ok=(b,m)=>{if(!b)throw Error(m);};
function envelope(D,anchors,alpha){
 const proj=[];
 for(let i=0;i<D.length;i++){
  const l=Math.max(...anchors.map(([k,z])=>z-Math.abs(D[i]-D[k])));
  const u=Math.min(...anchors.map(([k,z])=>z+Math.abs(D[i]-D[k])));
  ok(l<=u+1e-10,'infeasible anchors');ok(l>=alpha-Math.PI&&u<=alpha+Math.PI,'wrap');
  proj.push(Math.max(l,Math.min(alpha,u)));
 }
 return proj;
}
const D=[0,.3,.7,1,1.4,1.8,2.2],anchors=[[0,.8],[3,.2],[6,0]],v=envelope(D,anchors,0);
ok(v.every((t,i)=>!i||Math.abs(t-v[i-1])<=D[i]-D[i-1]+1e-10),'guard');
ok(anchors.every(([i,t])=>Math.abs(v[i]-t)<1e-10),'anchors');
ok(v.map(t=>Math.round(10*t)).join()==='8,5,1,2,0,0,0','clamp');
function H(N,A,d){
 if(N===1)return [[A]];
 return Array.from({length:A-(N-1)*d-d+1},(_,i)=>i+d).flatMap(a=>H(N-1,A-a,d).map(x=>[a,...x]));
}
for(let N=1;N<=6;N++)for(let A=N;A<=N+6;A++){
 const f=w=>w.reduce((n,a)=>(3*n+1)/2**a,17),val=f([A-N+1,...Array(N-1).fill(1)]);
 ok(H(N,A,1).every(w=>f(w)<=val),'affine envelope');
}
console.log('Seven-site exact clamp and relaxed Collatz caps checked.');
