# Two-anchor wheel 2503: all completions still agree by 168

Extend the [2803 certificate](https://github.com/eliottcassidy2000/math/blob/a8e32b4b745db5aa237c94e986f2be4a87985219/research/gilbreath-wheel-2803-all-completions-and-sharp-early-wall-obstruction.md) with the same indexed mod4 ending word of the first 1,048,576 half-gaps from prime3 through16,290,089. Do not add extra indexed prime anchors, unindexed positive witnesses, composite checks outside the wheel, or gap/height observations. The two endpoints and parity word are supplied.

At cutoff2503:
- 62634 ambiguous prime ranks in 23099 initial blocks; first ambiguity rank 435602.
- All 1198 overlapping input windows (512 output sites plus256 right collar, both ends expanded to forced candidate ranks) coalesce by row 168; no failed or guard-limited window.
- Maximum minimized peak width 4649, vertices 80662, edges 103603.
- Worst-width input window [967823,968594] coalesces at row166; its intermediate width grows beyond the previous hot peak then collapses.
- Independent earliest reference has maximum allowed envelope half-gap 99, first binary row 168, and all preceding leading wall entries1 (zero failures).

Use the exact NFA and suffix/prefix/suffix operations in [3001 replay](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md), with cutoff2503 and raw-state guard40000. Specifically:
```js
const z=setup(2503,halfGaps);
const W=512,T=256;
let done=0,maxT=0;
for(let j=Math.max(0,z.first-T);j<z.N-T;j+=W){
 let l=j,h=Math.min(z.N,j+W+T);
 while(l>0&&z.E[l]!==z.L[l])l--;
 while(h<z.N&&z.E[h]!==z.L[h])h++;
 let q=run(z,l,h,T,40000,1);
 if(q.t<0)q=run(z,l,h,T,40000,1,true);
 if(q.t<0)throw Error('unresolved '+l);
 maxT=Math.max(maxT,q.t);done++;
}
console.log({done,maxT});
```
Every global completion restricts to one complete path in each local NFA because the window endpoints are forced by the full two-anchor envelope. Every output cell of row168 affected by ambiguity belongs to at least one of these windows, since 256 collar≥168. The earliest tape supplies the binary reference and the first wall entries, so all completions have the same binary row168, and binary rows preserve the odd leading wall1 thereafter.

Reference replay:
```js
let a=new Uint16Array(z.N),cap=0;
for(let i=0;i<z.N;i++){
 a[i]=(z.C[z.E[i+1]]-z.C[z.E[i]])/2;
 cap=Math.max(cap,(z.C[z.L[i+1]]-z.C[z.E[i]])/2);
}
let n=a.length,r=0,wall=1;
while(r<=256){
 let max=0;for(let i=0;i<n;i++)max=Math.max(max,a[i]);if(max<=1)break;
 wall=Math.abs(2*a[0]-wall);if(wall!==1)throw Error('leading wall');
 for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
 r++;n--;
}
console.log({r,cap,wall});
```
This lowers the finite sufficient wheel bound from2803 to2503. With the earlier exact first-wall obstruction cutoff113, the finite sufficient/necessary bracket is now [127,2503]. It remains conditioned on the supplied indexed ending word, and does not solve infinite Gilbreath.
