# The 7/39 width-28 gap maximizer fails in a 57-sample factor

The [7/39 gap-share product](https://github.com/eliottcassidy2000/math/blob/4d80247a1e1b7d1152c928b75625295b4716d703/research/hadamard-rule30-width28-seven-over-thirty-nine.md) has one tight cycle, with gap word `411341113414111341113414134111342441413`. The complete prefix

    41134111341411134111341413

is disallowed already at width 26, without any restriction on initial state or exterior. Its first 83 samples are feasible in that exact strip but the 84th sample empties the bank. The shorter interior factor

    1341411134111341413

is forbidden at width **28**, with no stable-start or periodic-exterior assumption. It starts after seven complete gaps (22 sample intervals), so it needs only 62 samples including both marks. The replay checks the first 24 samples at width 24, lifts the resulting bank by all 16 outer-bit assignments, and then filters the rest at width 28. That widening is a superset, so emptiness proves the raw exclusion; nonemptiness of shorter supersets is not a sharpness claim.

The direct width-26 bitset trims it further. The **18-gap complete factor** `341411134111341413` (60 samples, starting at original offset 24) is already impossible. Starting instead at offset 27, its remaining 57 samples are still impossible, while the 56 samples starting at offset 28 are feasible (301 continuations). All factors ending earlier than the original final mark are feasible because the full first 83 samples are feasible. Thus the offset-27 factor is the unique inclusion-minimal contiguous sampled obstruction inside the original 84 samples, at width 26. It starts with one zero immediately before a mark: `41411134111341413` cannot occur as an interior marker-to-marker factor after any completed gap, since every gap contains at least one zero. The 60-sample complete factor is directly insertable even at an initial mark.

## Strictly below 7/39

Every return to the unique tight cycle in the old product reads its same period up to rotation. The 19-gap forbidden factor lies inside it. A tight run can visit no noncore vertex twice, nor leave the unique critical core and later return, since either event would create a different tight cycle. Once in the core it takes at most 38 edges to address the forbidden factor and then at most 19 more edges would finish that factor. The product has 30,631 vertices. Thus a conservative bound is that every consecutive block of 30,690 gaps contains an edge with positive integer potential slack. In particular

    39K − 7m ≤ 224 − floor(m/30690)

for K marked three-zero gaps among m complete gaps. Consequently 7/39−1/(39·30690) is a new strict upper bound, not an exact optimum. This concerns an alternating-center strip, not the eventual behavior of the public fixed singleton.

## Replay

The 84-sample claim uses a direct full-width bitset, with no projection.
    
```js
function exact(start,stop,w=26){
 const word="411341113414111341113414134111342441413",bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 const N=2**w,H=N/2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 let A=new Int32Array(N>>>5),B=new Int32Array(N>>>5);A.fill(-1);const out=[];
 for(let j=start;j<stop;j++){
  let n=0;B.fill(0);const parity=bits[j%bits.length]?0xaaaaaaaa:0x55555555;
  for(let i=0;i<A.length;i++){
   let u=A[i]&parity;
   while(u){
    const s=32*i+31-Math.clz32(u&-u),a=F(s,0,0),b=F(s,0,H);u&=u-1;
    let z=F(a,1,0),k=z>>>5,q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(a,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,0);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
   }
  }
  [A,B]=[B,A];out.push(n);if(!n)break;
 }
 return out;
}
const a=exact(0,84,26);
if(a.length!==84||a.slice(-5).join()!=="1968,2257,1136,1311,0")throw Error("width 26");
for(const [start,n,last] of [[24,60,0],[27,57,0],[28,56,301]]){
 const b=exact(start,84,26);if(b.length!==n||b.at(-1)!==last)throw Error("minimal suffix "+start);
}
```

For the shorter factor use the [projected-prefix replay](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md), replacing the final invocation by:

```js
const w="411341113414111341113414134111342441413",b="1341411134111341413";
const elapsed=w=>[...w].reduce((a,g)=>a+ +g+1,0);
if(w.slice(7,26)!==b||elapsed(w.slice(0,7))!==22||elapsed(b)!==61)throw Error("factor");
const r=hybrid(28,w,22,24,62);
if(r.n!==62||r.C[0]!==23216||r.C.slice(-5).join()!=="6071,6640,5488,6170,0")
 throw Error(JSON.stringify(r));
```
