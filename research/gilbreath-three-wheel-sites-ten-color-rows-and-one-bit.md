# The three-site Gilbreath wheel needs only ten full rows and one later bit

On the measured 8,192-half-gap panel, keep source residues mod 8, positive cap 36, starting prime 3, and off-wall colors modulo 8 in rows 1–10. At cuts 10, 19 and 22 use the odd-prime wheel through 23. The last observation is **either the 2's bit or the 4's bit of the cell at (row, zero-based column) = (13,15)**, seen at append 29. With these inputs all 8,191 later wall heights are at most one.

This combines the [three-site observer](https://github.com/eliottcassidy2000/math/blob/b839fc00345083fcac8e7b80b68709f716b25358/research/gilbreath-three-wheel-sites-thirteen-off-wall-rows.md) with the [ten-row wheel-free off-wall reset](https://github.com/eliottcassidy2000/math/blob/ea2d68f24594440a468919dbf6eb7ffc05a51816/research/gilbreath-ten-color-rows-sharp-wheel-reset-frontier.md). It strengthens the [single-bit startup using twelve full rows](https://github.com/eliottcassidy2000/math/blob/fc0e9c1ed6bf1463250cec4446885091fe3dd3f6/research/riemann-gilbreath-twelve-rows-one-shared-startup-bit.md). There are no measured wall colors, exact source gap reads, or extra prime anchors.

## Exact single-bit startup census

Use the exact right-diagonal scan through append 84, retaining the three-site wheel phase until the last cut and the past wall-failure flag throughout. In an offline diagnostic, carry the set of coordinates on which **every** history that reaches a state disagrees with the measured reference. At append n a state's new difference bits are determined by its diagonal, so union them into the set from its parent. When multiple parents merge, intersect these sets; union with a fixed set distributes over intersection. The final intersection over bad states gives precisely the bits which reject every bad history by themselves. The candidate bank for this census is all off-wall bits of rows 12 and 13 reached through append 84.

| Full supplied rows | Flagged states with no extra observation | Single bits in rows 12–13 that eliminate every flagged state |
|---:|---:|---|
| 8 | 518 | none |
| 9 | 150 | 2's or 4's bit at row 13, column 15 |
| 10 | 24 | same |
| 11 | 24 | same |
| 12 | 18 | same |

The positive replay actually applies each named bit as a filter at append 29, checking that all wall values through depth 83 are binary with only ten full rows. With the independent ten-row off-wall reset this yields a binary row 83. Subsequent absolute differences are XOR. The nine-row outcome in the table is for startup only; it does not claim a nine-row wheel-free bulk reset. The single-bit lower results pertain to the finite startup scan, not to arbitrary full-panel certificates.

## Replay
```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function isPrime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}function scan(K,bank,track,H,filter=0) {
 let data=[], live=[{d:[],prime:3,bad:false,first:[], common:0n}], max=1, row64=0;
 const last=22; const primes=[3,5,7,11,13,17,19,23];
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad,first,common} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if([10,19,22].includes(n)&&(bank?primes.some(q=>p!==q&&p%q===0):!isPrime(p)))continue;
     const f=step(d,u);if(n===29&&((f[13]^data[13])&filter))continue;
     if(f.some((x,j)=>j!==0&&j<=H&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p;
     const z=n<=3?[...first,u]:first;const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger)+"|"+z;
     const diff=(n>=14?BigInt((f[12]^data[12])&7)<<BigInt(6*(n-14)):0n)|(n>=15?BigInt((f[13]^data[13])&7)<<BigInt(6*(n-14)+3):0n),c=common|diff;
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger,first:z,common:c});else next.get(key).common&=c;
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 const bad=live.filter(s=>s.bad);let c=bad.reduce((z,s)=>z&s.common,(1n<<BigInt(6*(K-13)))-1n);
 return {bad:bad.length,max,forced:bad.length?Array.from({length:6*(K-13)},(_,i)=>i).filter(i=>c>>BigInt(i)&1n).map(i=>[14+Math.floor(i/6),12+Math.floor(i%6/3),i%3]):[]};
}

const startup=[8,9,10,11,12].map(H=>scan(84,1,true,H));
const bit2=scan(84,1,true,10,2),bit4=scan(84,1,true,10,4);
if(startup.map(x=>x.bad).join()!=="518,150,24,24,18"||
   startup.slice(1).some(x=>JSON.stringify(x.forced)!=="[[29,13,1],[29,13,2]]")||
   startup[0].forced.length||bit2.bad||bit4.bad)throw Error("census");
console.log({startup,bit2,bit4});
```
