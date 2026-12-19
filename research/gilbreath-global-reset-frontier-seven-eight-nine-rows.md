# Exact full-panel binary reset at seven, eight and nine supplied rows

For the 8,192-half-gap panel with source residues modulo 8 and cap 36, allow no arithmetic tests and no extra colors. The earliest off-wall binary row forced by the **entire finite color panel** is:

| Off-wall rows measured | First forced binary off-wall row | Append positions with a surviving hot value one depth earlier |
|---:|---:|:---|
| 7 | 86 | at depth 85: 358, 359, 360, 376, 377, 378, 379, 380, 4461 |
| 8 | 81 | at depth 80: 4267, 4450, 4460 |
| 9 | 81 | at depth 80: 4267, 4450, 4460 |

This extends [the lookahead correction with twelve measured rows](https://github.com/eliottcassidy2000/math/blob/2d3335c211846c5a4b8cd9e2082087060edd0fe8/research/heraclitus-gilbreath-lookahead-zero-bits-row81-two-row78.md). At depth 81, the formerly hot prefix at append 1,105 is killed by the supplied suffix even with only eight or nine rows. Hence the earlier startup banks for [eight rows with three bits](https://github.com/eliottcassidy2000/math/blob/5695511095d6c09910163c0a72082214424508c0/research/riemann-gilbreath-eight-color-rows-three-shared-bits.md) or [nine rows with one](https://github.com/eliottcassidy2000/math/blob/a2025852bec3423b2610e7c3d63a64e0b908fd61/research/gilbreath-nine-full-colors-one-bit-eight-wheel-tests.md) hand off at row 81 without a reset bit. For seven rows, every hot position seen at depth 85 still has a full continuation. In particular, later colors cannot improve the seven-row wheel-free reset of the [seven-row certificate](https://github.com/eliottcassidy2000/math/blob/28e56d38c1f741ba308706042f2cf7063ccb87ca/research/gilbreath-seven-color-rows-residue-only-wheel-depth86.md). Binary off-wall rows stay binary thereafter, so a survivor one depth earlier proves earliestness within this observation model.

## Exact hot-history transfer

Give each hot address that ever occurs in a legal prefix a separate flag. At each exact right-diagonal state keep the OR of flags attained by at least one history ending at that state. A transition depends on the state and current new half-gap, not the history. Thus if a successor is legal, every incoming flag has some path to it; merging by OR does **not** assert that different flags occur in the same history. The union at the end records exactly the hot addresses occurring in at least one full consistent tape. A flag that got set but disappears by the end is only a prefix obstruction. This is a finite measured-color result, without claims about unbounded primes.

## Standalone replay

```js
console.log((()=>{

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=86, P=[3,5,7], actual=primePanel();

function full(h){
const depths=[76,77,78,79,80,81,82,83,84,85,86], slots=[], counts=depths.map(()=>0);
let dat=[],live=new Map([["",[[],0n]]]),peak=1;
function update(d,u){const f=[u];for(let j=0;j<Math.min(d.length,D);j++)f.push(Math.abs(f[j]-d[j]));return f;}
for(let n=1;n<=N;n++){
 dat=update(dat,actual[n-1]);const at=[],next=new Map();
 for(const [d,flags] of live.values())for(let u=dat[0]&7||8;u<=36;u+=8){
  const f=update(d,u);if(f.some((v,j)=>j&&j<=h&&n!==j+1&&((v^dat[j])&7)))continue;
  let a=flags;
  for(let k=0;k<depths.length;k++){const j=depths[k];if(n<=j+1||f[j]<=1)continue;
   if(!at[k]){at[k]=1n<<BigInt(slots.length);slots.push([k,n]);counts[k]++;}
   a|=at[k];
  }
  const key=String.fromCharCode(...f);const old=next.get(key);if(old)old[1]|=a;else next.set(key,[f,a]);
 }live=next;peak=Math.max(peak,live.size);
}
let mask=0n;for(const v of live.values())mask|=v[1];
const surviving=depths.map(()=>[]);
slots.forEach(([k,n],i)=>{if(mask>>BigInt(i)&1n)surviving[k].push(n);});
return {h,peak,data:depths.map((j,i)=>[j,counts[i],surviving[i]])};
}

const all=[7,8,9].map(full);
for(const a of all){
 const j=a.h===7?86:81;
 if(a.data.find(r=>r[0]===j)[2].length||
    !a.data.find(r=>r[0]===j-1)[2].length)throw Error("frontier mismatch");
}
return all;
})());
```
