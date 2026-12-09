"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
let a=[[1n,1n,1n,0]], rows=0, eligible=0, strict=0, collision=0;
for(let k=0;k<15;k++){
 const D=1n<<BigInt(k),b=[],tagged=new Set(),plain=new Set();
 for(const [r,y,Q,s] of a)for(let e=0n;e<=1n;e++){
   const z=y+e*Q,w=z%2n,R=r+e*D,Y=w?(3n*z+1n)/2n:z/2n,A=w?3n*Q:Q,h=s+Number(w);
   assert(R>=1n&&R<=2n*D&&Y>=1n&&Y<=A,'rectangular fundamental rail');
   assert((2n*D*Y)*Q-(D*y)*A-e*D*A*Q===w*D*Q,'exact common-lift height');
   const matches=A>=2n*D;
   if(matches)strict++;
   b.push([R,Y,A,h]);rows++;
 }
 const n=2**(k+1);
 for(const [r,y,Q,s] of b){
   let z=r,p=1n,d=1n,ok=true;
   for(let j=0;j<=k;j++){if(z%2n){p*=3n;z=(3n*z+1n)/2n}else z/=2n;d*=2n;if(p<d)ok=false}
   assert(z===y&&p===Q,'literal samples');
   if(!ok)continue;
   assert(d*y*2n>=2n*r*Q && d*y*2n<=(2n*r+BigInt(s))*Q,'half-unit debt strip');
   const base=s+':'+String(y);if(plain.has(base))collision++;plain.add(base);
   const limbs=1n<<BigInt(Math.ceil(Math.log2(1+s/2)));
   const tag=base+':'+String(r%limbs);assert(!tagged.has(tag),'tag forces unique seed');tagged.add(tag);eligible++;
 }
 assert(b.length===n,'all dyadic tiles');a=b;
}
console.log(JSON.stringify({rows,eligible,untaggedCollisions:collision,stepPositiveRead:strict}));