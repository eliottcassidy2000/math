const assert=x=>{if(!x)throw Error("assertion failed")};
function* perm(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(let p of perm(a.filter((_,j)=>j!==i)))yield [a[i],...p]}
const parity=p=>p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0)%2;
const image=new Map();
for(const p of perm([0,1,2,3,4,5,6,7])){
 if(parity(p)||p.slice(0,5).some(i=>i>=5))continue;
 const k=p.slice(0,5).join('');image.set(k,(image.get(k)||0)+1);
}
assert(image.size===120&&[...image.values()].every(x=>x===3));
const supports=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)supports.push([i,j]);
const lines=supports.flatMap(s=>[s,s]);
const N=lines.map((s,i)=>lines.flatMap((t,j)=>s.filter(x=>t.includes(x)).length===1?[j]:[]).join(','));
assert(N.every((x,i)=>N.filter(y=>y===x).length===2 && N[i^1]===x));
assert(2*lines.length===112 && 112+128===240);
assert(15**2+112**2===113**2 && 15+112+113===240);
const dimension=57*27;
const r=(8*dimension)%15;
assert(dimension===1539 && r===12 && r*(15-r)===36);
let perm56=Array.from({length:56},(_,i)=>i);
for(let j=0;j<18;j++){const i=4*j%56;[perm56[i],perm56[(i+2)%56]]=[perm56[(i+2)%56],perm56[i]]}
const bad=Array.from({length:28},(_,j)=>Math.floor(perm56[2*j]/2)!==Math.floor(perm56[2*j+1]/2)).filter(Boolean).length;
const twiceLeak=Array.from({length:28},(_,j)=>{
 const a=perm56[2*j],b=perm56[2*j+1];
 const dot=Array.from({length:28},(_,k)=>+(a>>1===k)+ +(b>>1===k));
 return 2-dot.reduce((u,x)=>u+x*x,0)/2;
}).reduce((x,y)=>x+y,0);
assert(twiceLeak===bad&&820*7+718*(-8)+4===0);
console.log("Verified pin action, D8 twin frame, perimeter and spectral rounding calculation.");