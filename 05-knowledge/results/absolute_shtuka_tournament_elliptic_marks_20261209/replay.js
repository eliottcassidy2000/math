"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=x=>(x%13+13)%13;
const inv=b=>Array.from({length:12},(_,i)=>i+1).find(x=>mod(x*b)===1);
const sq=new Set(Array.from({length:12},(_,i)=>mod((i+1)**2)));
const pairs=new Set(),traces=new Set();
for(let t=0;t<13;t++)for(let b=1;b<13;b++){
 const d=mod(12-t),c=mod((t*d-3)*inv(b));
 assert(c!==0&&mod(t*d-b*c)===3,'irreducible');
 traces.add(mod(4*t+7*d));pairs.add(t+':'+sq.has(b));
 assert(mod(9*b*c)!==0,'nonzero additive commutator');
}
assert(traces.size===13&&pairs.size===26,'joint-frame counts');
const delta=(a4,a6)=>{const b2=-4n,b4=2n*a4,b6=1n+4n*a6,b8=-a4*a4-4n*a6-1n;return -b2*b2*b8-8n*b4**3n-27n*b6*b6+9n*b2*b4*b6};
const models=[[-7820n,-263580n],[-10n,-20n],[0n,0n]];
const disc=models.map(x=>String(delta(...x)));
assert(disc.join(',')==='-11,-161051,-11','level-11 discriminant fibre');
console.log(JSON.stringify({traces:traces.size,polarizedClasses:pairs.size,disc}));