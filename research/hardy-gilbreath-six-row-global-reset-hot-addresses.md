# Six measured rows: exact first full-panel off-wall reset

With the 8,192-half-gap panel, positivity, cap 36 and all measured mod-8 source residues, keep off-wall color rows 1–6 only. No wheel or other arithmetic test is applied in this off-wall calculation. The first forced binary off-wall row is exactly **86**, as in the seven-row version of [Paley's global frontier](https://github.com/eliottcassidy2000/math/blob/9065924e620c08d8fe5e2f52625ca62206711c92/research/gilbreath-global-reset-frontier-seven-eight-nine-rows.md). All ten hot locations at depth 85 survive the full supplied panel: append positions 358, 359, 360, 371, 376, 377, 378, 379, 380 and 4461. The extra hot address over the seven-row model is append 371 (column 285 at depth 85, zero based), not a prefix-only artifact. This complements [the six-row threshold startup](https://github.com/eliottcassidy2000/math/blob/76fb5f7c6b5d15bd09ffb992b6f883fa5f02a555/research/gilbreath-single-upper-threshold-all-first-84-sites.md), which verifies the wall separately.

Every state in the forward scan is the true partial right diagonal for some compatible half-gap sequence, not a product of marginal domains. Track a bit for every hot address and take the union of incoming history bits at merged states; a flag present at the end has some exact globally extending trace. Off-wall binarity is monotone in depth on any tape: a later off-wall cell uses only the preceding off-wall entries. Therefore survival at even one depth-85 address proves the sharp lower bound. None of this claims an infinite Gilbreath proof.

The full-state replay below is adapted from Paley's reference. An independent sparse replay stored only the signed differences from the reference diagonal. Unstored trailing zeros are exact: at the next step, once the old discrepancy has expired and the current new discrepancy vanishes, the rest of the new discrepancies satisfy the same recursion as the reference.

```js
console.log((() => {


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
const depths=[83,84,85,86], slots=[], counts=depths.map(()=>0);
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


const a=full(6);
if(a.data[3][2].length||a.data[2][2].join()!=="358,359,360,371,376,377,378,379,380,4461")throw Error("wrong exact survivors");
return a;
})());
```
