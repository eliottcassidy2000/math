import assert from 'node:assert/strict';
const t0=1/Math.sqrt(2),t1=2/Math.sqrt(5);
const A=p=>(1+p)/Math.hypot(1,1+p),B=p=>-1/Math.hypot(1,1+p)-A(p);
function estimate(n){
 let v=0;
 for(let j=1;j<n;j++){
  const l=1/(j+1),u=1/j,p=(l+u)/2;
  const m=Math.round(1/(2*p)),s=Math.sign(1-2*m*p);
  v+=s*(A(u)-A(l)-2*m*(B(u)-B(l)));
 }
 const base=4*(1-t1)+2*(t1-t0);
 return [base+2*v,base+2*v+1/(n*n*Math.sqrt(8))];
}
function octant(R){
 const h=x=>Math.floor(Math.sqrt(R*R-x*x));
 const runs=[];let current=[];
 const end=()=>{if(current.length)runs.push(current);current=[];};
 for(let x=1;x<=R;x++){
  const y=h(x);
  if(y<3||x-y<3||x===R||h(x+1)>=y){end();continue;}
  if(current.length){const [u,v]=current.at(-1);if(x!==u+1||v-y!==1)end();}
  current.push([x,y]);
 }
 end();
 const color=[0,0];
 for(const G of runs){const [x,y]=G[0];color[(x+y)&1]+=Math.ceil(G.length/2);}
 return {R,perColor:color.map(v=>8*v),scaled:color.map(v=>8*v/R)};
}
let z=estimate(1024);
console.log({constant:z});
for(const R of [100,1000,10000,100000,1000000])console.log(octant(R));
assert.ok(z[0]>.79&&z[1]<1);