# A single rim edit keeps a replicated Rule 30 clock alive for almost half a block

[Dyadic letter replication stretches the antipodal prefix clock](https://github.com/eliottcassidy2000/math/commit/f6b8a4251020d82784c687b2bac5636f79af977a), but its effect on Rule 30 depends sharply on *where* an odd defect is introduced. Expand each input bit into an even block of b≥16 copies around a ring. Assume there is an even, positive number of falling block boundaries. Change the bit three positions before one 1→0 boundary, counting the first zero as position zero. Then the expanded word has **odd weight in every row through time b/2−1**, including time zero. By contrast, changing one bit at the center of any block always yields an even row by time four.

At a dyadic full seam length these are statements about admissibility for the [fixed-tag tetrahedral clocks](https://github.com/eliottcassidy2000/math/commit/d5a419596ace81ec9e2f0cc417ee6a220e44b84f). The constructed history is deterministic, complementary to the [random cyclic survival law](https://github.com/eliottcassidy2000/math/commit/fabb911a222f409a7de9af0c1081bd761399c7d0). We do not claim survival after the first possible packet interactions.

## Exact traveling rim defect on the line

Let x be any finite-support state whose rightmost 1 is at r and whose penultimate position r−1 is zero. Let y add a second 1 at r+2. Under Rule 30 the rightmost position of x advances to r+t, and the XOR between the two rows is

    t even: one 1 at r+t+2;
    t odd:  three 1s at r+t, r+t+1, r+t+2.

In particular the two total parities differ at every time, even though there can be completely arbitrary structure behind their shared rim.

For the proof write R for the moving rightmost position and let w be its left neighbor in the x row. At the next tick, the last two bits of x are w XOR 1 and 1, so w alternates between 0 and 1. When the only extra error is at R+2, the local truth table produces three differences at R+1,R+2,R+3, the next rim triple. In the odd row the triple consists of removing the rightmost 1 at R and adding ones at R+1,R+2. The old w is then 1. Consequently the changed right input at R−1 is masked by its center 1. At R,R+1,R+2 the old and new outputs agree; only the new position R+3 differs. This proves the two-state traveling pattern by induction, without using a global parity conjecture for the single seed. In particular the time-t parities of seeds 1 and 101 are always opposite.

## The falling-boundary construction

After the first update of a replicated row, constant-block interiors are zero (even 111 maps to 0). An ordinary 0→1 boundary gives the packet 11 across its seam; a 1→0 boundary gives one 1 at the first zero. The number of rises equals the number of falls. The chosen modification at −3 is a single hole inside a run of ones. Its only extra first-row output is at −2; it therefore turns that one falling packet into 101, up to translation.

The initial packet supports have minimum separation b−2. For time t with 1≤t≤b/2−1, no radius-(t−1) receptive interval of the first row meets two packets. Thus their total parities add as if each packet were evolved on the line alone. Since there are evenly many rises and falls, the original unedited packet contributions cancel in pairs. Replacing one 1 packet by 101 changes total parity by one at every such time by the rim identity. Time zero is odd because the replication factor is even and exactly one bit was changed. An odd number of falls would instead fail at time one for this same modification.

For the contrasting interior edit, use index b/2 of a block counted from zero. In a zero block its extra packet is the first iterate of the single seed; in a one block the first-row extra packet is a lone 1. If the number of falls is odd, time one already gives even total parity. Otherwise the unedited packets again cancel until the relevant time: at b≥16 the required receptive intervals through time 3 for a zero block and through time 4 for a one block are separate. The single-seed row has its first even parity at time 3 (its initial parity history is 1110). This forces failure at time 3 or 4, respectively.

The replay checks the rim identity for 8,192 row pairs with varied interior seeds, and checks all binary eight-block words at several replication factors, including 17,024 falling-boundary steps and 6,144 central edits.

```js
const step=x=>(x<<1n)^(x|(x>>1n)),pc=x=>{let p=0;for(;x;x&=x-1n)p^=1;return p;};
let rimChecks=0;
for(let w=1;w<128;w+=2){
 let x=(1n<<256n)|(BigInt(w>>1)<<249n),y=x^(1n<<258n);
 for(let t=0;t<128;t++){const p=BigInt(256+t);
  const d=t%2?7n<<p:1n<<(p+2n);
  if((x^y)!==d)throw Error(['rim',w,t]);
  x=step(x);y=step(y);rimChecks++;
 }
}
const at=(w,i)=>w>>i&1;
let clockChecks=0,interiorChecks=0;
for(const b of [8,16,32,64]){
 const W=8*b,M=(1n<<BigInt(W))-1n,block=(1n<<BigInt(b))-1n;
 const rule=x=>{
  const l=((x<<1n)&M)|(x>>BigInt(W-1)),r=(x>>1n)|((x&1n)<<BigInt(W-1));
  return l^(x|r);
 };
 for(let w=0;w<256;w++){
  let x=0n,falls=[];
  for(let i=0;i<8;i++){
   if(at(w,i))x|=block<<BigInt(i*b);
   if(at(w,i)&&!at(w,(i+1)%8))falls.push((i+1)*b%W);
  }
  for(const k of falls){
   let y=x^(1n<<BigInt((k-3+W)%W));
   if(!pc(y))throw Error('initial');
   if(falls.length%2){if(pc(rule(y)))throw Error('odd-count corner');clockChecks++;continue;}
   for(let t=1;t<b/2;t++){y=rule(y);if(!pc(y))throw Error(['clock',b,w,k,t]);clockChecks++;}
  }
  if(b>=16)for(let j=0;j<8;j++){
   let y=x^(1n<<BigInt(b*j+b/2)),ok=true;
   for(let t=1;t<=4;t++){y=rule(y);ok&&=Boolean(pc(y));}
   if(ok)throw Error(['interior',b,w,j]);interiorChecks++;
  }
 }
}
console.log({rimChecks,clockChecks,interiorChecks});
```
