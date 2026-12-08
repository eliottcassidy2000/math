'use strict';
const a=require('node:assert/strict'), f=x=>(x*x*x-x)/6, G=(x,s)=>5*f(x)+3*x+s;
for(let x=3;x<300;x++)for(const s of [-1,1]){
  a.equal([2,-1,-1,0,0].reduce((t,d)=>t+f(x+s*d),0),G(x,s));
  const m=4*x+s,k=(m-1)/2,c=k*k%m;
  a.deepEqual([Math.min(c,m-c),Math.max(c,m-c)],[x,3*x+s]);
  a.equal(G(2*x+s,-s)-2*G(x,s),5*x*(x+s)**2);
  a.equal(G(2*x+s,-s)-8*G(x,s),10*s*x*x-8*x-6*s);
}
for(let k=1;k<=6;k++)for(const y of [1,5,7,11,17,19,23,25,37]){
  const m=3**(k+1),p=2*3**k,seen=new Set();let z=y%m,sterile=0;
  for(let i=0;i<p;i++){a.equal(seen.has(z),false);seen.add(z);const s=z%3===1?1:-1;if((z-s)%9===0)sterile++;z=2*z%m;}
  a.equal(z,y%m);a.equal(sterile,p/3);
}
const inv=y=>Array.from({length:6},(_,i)=>{const z=y*2**(i+1),s=z%3===1?1:-1;return [(z-s)/3,s]});
a.deepEqual(inv(1),[[1,-1],[1,1],[3,-1],[5,1],[11,-1],[21,1]]);
a.deepEqual(inv(7),[[5,-1],[9,1],[19,-1],[37,1],[75,-1],[149,1]]);
const oddPart=n=>{while(n%2===0)n/=2;return n};
for(const [s,cycle] of [[1,[1]],[-1,[1]],[-1,[5,7]],[-1,[17,25,37,55,41,61,91]]])cycle.forEach((x,i)=>a.equal(oddPart(3*x+s),cycle[(i+1)%cycle.length]));
console.log('Checked the table address, signed cubic lift, and inverse hexagon.');
