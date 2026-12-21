# Two plateaus suffice for pure omission failures of every order

[Cauchy's bounded-gap construction](https://github.com/eliottcassidy2000/math/blob/49cbc63233cb80884f2095d9866b83f14f1b79e8/research/cauchy-gilbreath-unbounded-pure-omissions-bounded-gap-integer-tapes.md) puts a long zero plateau after each of k−3 unit drivers. A pure k-omission witness actually needs only **two plateaus**. Combined with the [Pascal tap reserve](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md), the length of the synthetic bounded-gap tape falls from O(k⁴) to **O(k^(1+log₂3))**.

Let k≥4 be even. Prescribe the old right edge
~~~
2, 1^(k−4), 0^L, 1, 0^L,
~~~
padding with zeros to a power-of-two length. Append k+1 unit half-gaps and make the k interior points optional. The old edge has the same total amplitude k−1 as Cauchy's construction, and is realized by the same inverse using only half-gaps 1 and 2. The power-of-two parity check still makes the first gap 1: the prescribed edge contains k−3 ones. All earlier bottoms are binary because every inverse edge is binary off its first entry.

## The two-plateau handoff

The full omission merges to a single half-gap k+1, hence exits at 2. In every proper omission pattern the first part x is at most k. After the old 2 and k−4 consecutive ones, the entering height is in {0,1,2}. If it is 1, the entire first plateau is a block of ones on the new edge. If it is 0 or 2, the single old 1 between the plateaus sends it to 1, so the second plateau is a block of ones. In all cases the first new edge is thereafter binary. This is the essential economy: the two possible binary phases (and the leftover height 2) need only two shared sites of entry, not one plateau for every possible first gap.

## Saving the reserve by retaining Lucas support

Align the newly appended edges as in Cauchy's proof. In whichever L-site plateau has all ones on the first new edge, let r≥2 be the next edge needing to cool. Once all earlier edges are binary on the common suffix, the first edge is the (r−2)-fold backward XOR difference of edge r−1 there. In a window of U sites of edge r−1 within the already binary plateau, there are U−(r−2) old unit outputs whose stencils lie fully in the window. Each 1 in the window can contribute to at most 2^popcount(r−2) outputs. Thus U=(k−2)·2^popcount(r−2)+(r−2)+1 guarantees at least k−1 ones, enough to cool the next height (at most k) to the binary range.

Reserve these windows consecutively for r=2,…,k+1, plus two sites of boundary slack:
~~~
L = 2 + (k−2) Σ_(j=0)^(k−1) 2^popcount(j) + k(k+1)/2.
~~~
All proper omissions now stay binary at every bottom. Because the sum is bounded by 3^ceil(log₂ k), the total raw tape length is O(k^(1+log₂3)), including power-of-two padding. Nonadjacent baked-in deletions reduce an even-order witness to odd order and to order two without raising the original gap cap; use Cauchy's small order-one example.

For comparison, if a cap-two anchor is binary off its first entry and the full k+1 merge exits at height exactly 2, it must have old driver sum k−1 (once the height becomes binary it cannot later leave that range on a binary tail). Such anchors have length at least k−2. The shorter construction is not claimed optimal.

This is an integer-tape construction, not a prime or local-admissibility realization. It merges the marked seam and the all-layer Pascal comparison without throwing away the original dependency.

```js
function app(E,x){const A=[x];for(const y of E)A.push(x=Math.abs(x-y));return A;}
function pop(x){let a=0;for(;x;x&=x-1)a++;return a;}
function anchor(k){
 const L=2+Array.from({length:k},(_,j)=>(k-2)*2**pop(j)+j+1).reduce((a,b)=>a+b,0);
 let E=[2,...Array(k-4).fill(1),...Array(L).fill(0),1,...Array(L).fill(0)];
 let m=1;while(m<E.length)m*=2;while(E.length<m)E.push(0);
 let D=E.slice(),rev=[];
 while(D.length){
   rev.push(D[0]);let C=[];
   for(let i=0;i<D.length-1;i++)C.push(i===0?(D[0]===D[1]?D[0]+D[1]:D[0]-D[1]):(D[i]^D[i+1]));
   D=C;
 }
 let B=[];
 for(const a of rev.reverse()){
  if(a!==1&&a!==2)throw Error("gap");
  B=app(B,a);if(B.at(-1)>1)throw Error("old bottom");
 }
 if(String(E)!==String(B)||app(E,k+1).at(-1)!==2)throw Error("anchor");
 let count=0;
 function go(d,r){
  if(!r){count++;return;}
  for(let a=1;a<=Math.min(k,r);a++){const b=app(d,a);if(b.at(-1)>1)throw Error("proper omission");go(b,r-a);}
 }
 go(E,k+1);
 if(count!==2**k-1)throw Error("composition census");
 return {k,L,m,count};
}
console.log([4,6,8,10,12].map(anchor));
```
