# Sharp global five-symbol fibers under the mod-3 wheel

Fix an odd starting point of residue 1 modulo 3, require each endpoint to avoid 0, and use half-gaps 1 through 5. Pin both the sum and the whole left exit register. For t>=3 trailing gaps after the first one, the **global** largest fiber is
`3 * 2^(t−3)`.
The only maximizing register is (2,1,...,1), and both of its two spans `3t` and `3t+2` attain the maximum. For starting residue 2 reflect each half-gap by x↦6−x; the maximizing register starts with 4 and the two spans are 3t+4 and 3t+6. This closes the gap between the upper and lower bounds in [Riemann's wheel-three result](https://github.com/eliottcassidy2000/math/blob/c02cb195fe53fdde2c8c3c190a16df15c6603422/research/riemann-gilbreath-five-symbol-wheel3-exit-fibers.md).

**Wheel and parity.** At an allowed residue, an odd gap has two options (hold with 3, or switch with the unique choice of 1 or 5); an even gap has one option, a forced switch. The first exit fixes the initial gap and the Pascal parity transform fixes every gap parity. The pinned endpoint fixes total switch parity, so if a trailing even site exists, the fiber is at most 2^(t−2): put e>=1 forced switches in their named positions, and if any odd positions remain, exactly half of the 2^(t−e) legal hold/switch words end in each residue. If no odd positions remain, the fiber has at most one word.

**All trailing sites odd.** If the first gap is also odd, rescale the entire tape by w↦(w−1)/2. The scaled diagonal is determined by the given exit data, and its parity fixes precisely which original gaps are 3. The remaining positions must switch, so starting residue determines each gap and the fiber is injective. If the first gap is even, it must be 2 at starting residue 1. Put u=(w−1)/2 on the tail. As in [the finite-alphabet fiber proof](https://github.com/eliottcassidy2000/math/blob/a25a0db08d6dbd1242e168e7d3bf80c532ecdcdc/research/weil-gilbreath-five-symbol-fiber-unique-span-and-half-trinomial.md), any nonconstant exit register forces a specific first part of the tail: a string of zeros in u followed by 2. This fixes at least the first hold/switch choice. Then pinning the endpoint leaves at most 2^(t−2) words. The constant register instead has the two branches counted by Riemann: first tail gap 3, or first tail gaps 1,3. Their free choices split evenly between the two final residues. The alternating switches 1,5 make total span depend only on that final residue, yielding exactly 2^(t−2)+2^(t−3) lifts per span. This is strictly better than every other register for t>=3.

This uses the same signed seam as the [three-symbol mod-three fiber](https://github.com/eliottcassidy2000/math/blob/61b955bd21e42aefd19a56838cae83a30b4b9df8/research/gauss-gilbreath-three-symbol-exit-fibers-exact-wheel3.md), but here an odd lane has both an actual hold and an actual switch. The endpoint mark fixes a parity class of the binary choices, not simply their number. This is a residue wheel, not primality or consecutive-survivor adjacency.

```js
function census(t,start){
 const n=t+1,E=Array.from({length:n+1},()=>[]),L=[],H=new Map();
 function visit(i,s){
  if(i===n){const k=s+"|"+L.join();H.set(k,1+(H.get(k)??0));return;}
  for(let x=1;x<=5;x++)if((start+2*(s+x))%3){
   let y=x;E[i+1][0]=y;for(let j=0;j<i;j++)E[i+1][j+1]=y=Math.abs(y-E[i][j]);L[i]=y;
   visit(i+1,s+x);
  }
 }
 visit(0,0);let v=0,A=[];for(const [k,x] of H){if(x>v){v=x;A=[];}if(x===v)A.push(k);}
 const head=start===1?2:4,spans=start===1?[3*t,3*t+2]:[3*t+4,3*t+6],diag=[head,...Array(t).fill(1)].join();
 if(v!==3*2**(t-3)||A.sort().join(";")!==spans.map(s=>s+"|"+diag).sort().join(";"))throw Error(JSON.stringify({t,start,v,A}));
}
for(let t=3;t<=12;t++)for(const start of [1,2])census(t,start);
```
