// Independent complete check of the span-330 blocker certificate.
const x=[0];for(const d of "3732184878487626781518151878489")x.push(x.at(-1)+Number(d));
const wheel=[3,5,7,11,13,17], holes=Array.from({length:166},(_,i)=>i).filter(i=>!x.includes(i)&&wheel.every(p=>(72461+2*i)%p));
if(x.length!==32||holes.length!==31)throw Error("size");
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const triples=[];
for(let p=19;p<=165;p++)if(prime(p))for(let r=0;r<p;r++)if(!x.some(i=>i%p===r)){
 const h=holes.filter(i=>i%p===r);if(h.length>3)throw Error("four-hole class");if(h.length===3)triples.push([p,h]);
}
if(triples.length!==8)throw Error("triple list");
let max=0;for(let b=0;b<1<<triples.length;b++){
 const labels=new Set(), seen=new Set();let ok=true;
 triples.forEach(([p,h],i)=>{if(b>>i&1){if(labels.has(p)||h.some(n=>seen.has(n)))ok=false;labels.add(p);h.forEach(n=>seen.add(n));}});
 if(ok)max=Math.max(max,labels.size);
}
if(max!==4)throw Error("triple packing");
const z=130572716189415553025526376211n, modulus=161848570332357840147249318285n;
const labels=[19,23,29,31,37,43,47,53,59,61,73,101,103,149];
if(z%2n!==1n||modulus%2n!==1n||z%255255n!==72461n||labels.some(p=>modulus%BigInt(p)))throw Error("CRT");
const covered=(o)=>labels.some(p=>(z+2n*BigInt(o))%BigInt(p)===0n);
if(!holes.every(covered)||x.some(covered))throw Error("cover");
console.log("14 blockers cover all 31 holes; at most 4 disjoint triples.");
