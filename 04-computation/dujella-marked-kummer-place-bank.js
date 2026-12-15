
const assert=require("node:assert/strict");
const root=[-18326158656n,9384104640n,8942054015n], unit=[-1,2,3,5,7,17,29,79,263,433];
const pts=[[2188064030n,-7124272297330n],[-2815745040n,-214568724545880n],[3643261410n,-122557804465830n],[-1236230160n,203972501847720n]].map(([x,y])=>[4n*x,8n*y+4n*x]);pts.push([root[0],0n]);
const prod=(R)=>R.reduce((u,v)=>u*v,1n);
for(const [x,y] of pts)assert.equal(y*y,prod(root.map(r=>x-r)));
function dbl([x,y]){
 const a2=-root.reduce((a,b)=>a+b,0n),a4=root[0]*root[1]+root[0]*root[2]+root[1]*root[2];
 const b=2n*y, a=3n*x*x+2n*a2*x+a4;
 assert.equal((a*a)%(b*b),0n);const nx=a*a/(b*b)-a2-2n*x;
 assert.equal(a*(x-nx)%b,0n);return [nx,a*(x-nx)/b-y];
}
assert.deepEqual(dbl(dbl(pts[3])),[root[1],0n]);
function mask(n){
 let m=0;for(let i=0;i<unit.length;i++){const p=BigInt(unit[i]);if(p===-1n){if(n<0n){m^=1;n=-n;}continue;}while(n%p===0n){n/=p;m^=1<<i;}}
 let a=0n,b=n+1n;while(b-a>1){const u=(a+b)/2n;if(u*u<=n)a=u;else b=u}assert.equal(a*a,n);return m;
}
const Y=pts.map(([x])=>root.slice(0,2).map(r=>mask(x===r?prod(root.filter(q=>q!==r).map(q=>r-q)):x-r)));
const bit=x=>{let n=0;while(x){n^=1;x&=x-1;}return n;};
function M(mask){return [0,1].map(j=>Y.reduce((v,R,i)=>v|(bit(mask&R[j])<<i),0));}
function inject(s,x){let z=s;for(let i=0;i<32;i++)if(s&(1<<i))z|=1<<(i^x);return z;}
function bank(rows){return rows.reduce(inject,1);}
function chi(x,p){if(x===-1)return p%4===3;let a=x%p,y=1,n=(p-1)/2;while(n){if(n&1)y=y*a%p;a=a*a%p;n>>=1;}return y===p-1;}
const at=p=>M(unit.reduce((v,x,i)=>v|(Number(chi(x,p))<<i),0));
const at2=[0,1].map(j=>[0,1,2].map(k=>Y.reduce((v,row,i)=>{
 let u=1;for(let a=0;a<unit.length;a++)if(a!==1&&(row[j]&(1<<a)))u=(u*unit[a]+8)%8;
 return v|((k===0?!!(row[j]&2):k===1?u%4===3:u===3||u===5)<<i);
},0))).flat();
assert.deepEqual(at2,[5,17,10,5,17,10]);assert.equal(bank(at2.concat(at(11))),-1);
assert.equal(bank([11,13,19].flatMap(at)),-1);
assert.equal(bank([53,59,73].flatMap(at)),-1);
const nulls=(rows)=>Array.from({length:31},(_,i)=>i+1).filter(x=>rows.every(y=>!bit(x&y)));
assert.deepEqual([[53,59],[53,73],[59,73]].map(x=>nulls(x.flatMap(at))),[[24],[16],[31]]);
const types=[...new Set(Array.from({length:1<<10},(_,u)=>M(u).join(",")))].map(x=>x.split(",").map(Number));
assert.equal(types.length,256);assert.equal(types.filter(x=>bank(at2.concat(x))===-1).length,96);
let hist=[new Set([1])], coeff={};for(let i=1;i<=5;i++)hist.push(new Set([...hist.at(-1)].flatMap(s=>Array.from({length:31},(_,x)=>x+1).filter(x=>!(s&(1<<x))).map(x=>inject(s,x)))));
for(let i=0;i<=5;i++){const j=5-i,mu=(-1)**j*2**(j*(j-1)/2);for(const s of hist[i]){let n=types.filter(([a,b])=>(s&(1<<a))&&(s&(1<<b))).length;coeff[n]=(coeff[n]??0)+mu;}}
assert.deepEqual(Object.values(coeff),[-512,1280,-672,-368,268,34,-30,-1,1]);
assert.equal(Object.entries(coeff).reduce((s,[k,v])=>s+Number(k)**3*v,0),8805888);
console.log({Y, at2, primes:[11,13,19,53,59,73].map(p=>[p,at(p)]), types:types.length, coeff});
