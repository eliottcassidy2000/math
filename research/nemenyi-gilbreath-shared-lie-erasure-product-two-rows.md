# The shared lie and erasure cost exactly 4N+3 attempts in two rows

Take N independently selected actual-prime panels from the [full depth-13 raw seam fibre](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md). Recover each panel's four-phase parity word, with at most one wrong report and one announced erasure **shared globally**. Each query reads one named parity cell on one panel, with no cell rereads. Then the worst-case adaptive budget is **4N+3** using only depths 13 and 14. Allowing more rows or original raw affine reads does not lower it. For fixed banks the comparison is **8N** using these two rows versus **7N** if depth 15 is also allowed.

## A clean block bank in which every check has a substitute

Write the unknown even word as a,b,c,a+b+c, with bit operations over F2. Instead of asking directly for its four phases, ask for
```
A=a, B=a+b, C=c, D=b+c.
```
A and C are depth-13 reports, each with a different-cell copy. B and D are depth-14 reports at positions 0 and 1, each also with multiple physical copies. The relation A+B+C+D=0 is the only relation; any consistent bank identifies the output. Replace an erased report with a fresh copy of that linear check. Only one erasure is available globally, so this costs at most one additional attempt in the entire run.

A parity failure proves that the sole lie was in the four reports of that block. Query a fresh b at depth 13 (positions 1 and 5 are available). Since b=A+B=C+D, this locates the corrupted report in either the pair (A,B) or (C,D). A fresh report of either member of the located pair distinguishes the two candidates. If an earlier erasure used up copies of one member, use the other. If this final query itself is erased, query the other member: neither member had previously lost a copy in that case. An erasure on the split check b can be replaced by its second copy. Thus at most two non-erased extra reads are needed, on only one panel. The other blocks can continue using the four-read check even if the lie is already spent. This gives 4N+2 successful reports plus at most one erased attempt.

## Optimality

Let the adversary erase the very first attempt. It gives no information about any panel and spends none of the lie budget. The [one-lie direct-product lower bound with higher-row checks](https://github.com/eliottcassidy2000/math/blob/6cd86133224983107ada1f1f2b56733e15ec958e/research/erdos-gilbreath-raw-seam-shared-lie-direct-product.md) requires at least 4N+2 further attempts. This also applies if all original raw reports and additional single-cell parity reports are permitted: the affine direct-product lower bound has rank three per output, a one-panel lower bound of six even for arbitrary binary questions, and no cross-panel queries. Removing the erased physical cell cannot make the remaining problem easier.

For a fixed bank either fault can concentrate on any selected panel, so every panel must have a complete one-panel fixed bank. The [two-row eight-report optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/04ff3a21e174462dc86b5f3395167149547902da/concepts/marked-path-jet-comparison/gilbreath-two-row-one-lie-one-erasure-seven-eight.md) and the [three-row seven-report optimum](https://github.com/eliottcassidy2000/math/blob/c089378aeba719e60d28999192d2c8551b594d92/research/nemenyi-gilbreath-next-row-checks-sharp-phase-budget.md) yield the stated fixed costs in their respective output-only menus.

The blocks need not concatenate and the decoder recovers parity, not the exact integer row or the six raw hidden bits.

## Replay all states and fault placements through three panels

```js
const cells=[1,2,4,7,1,2,4,3,6,3,6,3,6];
const par=x=>((x>>2)^(x>>1)^x)&1;
function decode(W,lie,erase){
 let count=0;
 const out=W.map(w=>{
  let used=new Set();
  const obs=c=>{
   const i=cells.findIndex((v,j)=>v===c&&!used.has(j));
   if(i<0)throw Error("no fresh cell");
   used.add(i); ++count;
   return count===erase?-1:(par(w&c)^+(count===lie));
  };
  const read=c=>{const a=obs(c);return a<0?obs(c):a;};
  let B=[1,3,4,6], v=B.map(read);
  if(v.reduce((a,b)=>a^b,0)){
   const i=read(2)===(v[0]^v[1])?2:0;
   let j=i;
   if(cells.every((c,k)=>c!==B[j]||used.has(k)))j=i+1;
   let seen=obs(B[j]);
   if(seen<0){j=2*i+1-j;seen=obs(B[j]);}
   if(seen<0)throw Error("two erasures");
   v[seen===v[j]?2*i+1-j:j]^=1;
  }
  return v[0]+2*(v[0]^v[1])+4*v[2];
 });
 return {out,count};
}
const maxima=[];
for(let n=1;n<=3;n++){
 let max=0,cap=4*n+3;
 for(let k=0;k<8**n;k++){
  const W=Array.from({length:n},(_,j)=>(k>>(3*j))&7);
  for(let lie=0;lie<=cap;lie++)for(let erase=0;erase<=cap;erase++){
   if(lie&&lie===erase)continue;
   const {out,count}=decode(W,lie,erase);
   if(out.join()!==W.join())throw Error("bad output");
   max=Math.max(max,count);
  }
 }
 if(max!==cap)throw Error("bound not attained");
 maxima.push(max);
}
console.log(maxima);
```
