# The four-name swap polytope has normalized volume 5,206,946

The [six-swap support](https://github.com/eliottcassidy2000/math/blob/c07067fc5e4699f692194abe6bf41994cb033e55/research/erdos-gilbreath-full-swap-ledger-support.md) and its [face lattice](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md) give a lattice polytope P in the five-dimensional affine lattice Σx=23. The complete Ehrhart numerator is

    h*(z) = 1 + 74592z + 1389000z² + 2831374z³ + 888837z⁴ + 23142z⁵.

In particular the normalized volume is 5,206,946, or 5,206,946/6,436,343 of the full nonnegative simplex at the same sum. All five zeros of h* are distinct, real and negative: its signs at −40, −30, −1, −1/2, −1/20, 0 alternate −,+,−,+,−,+. This is an exact observation for four names, not a real-rootedness conjecture resolved for larger charts.

## Why dilates count aggregate ledgers

For every full permutation chart size (and arbitrary pooling of colors), every integer point of tP is the aggregate of t individual tree ledgers: no new holes appear on dilation. Use t disjoint copies of the chart with their edge colors identified. For any subset of colors the graphic rank is t times the one-copy rank. Thus the [graphic/partition matroid intersection test](https://doi.org/10.1016/S0167-5060(08)70817-3) is exactly the dilated system, and an independent set of total t(n!−1) must be a spanning tree in each copy. The converse is addition of their ledgers. This counts distinct vectors, not ordered t-tuples of trees.

## Replay

At dilation t, the sum is 23t, each edge cap is 12t, opposite-pair caps are 18t, and triangle caps are 20t. In the coordinate order 12,13,14,23,24,34, fix the first four coordinates a,b,c,d. The last two sum to R=23t−a−b−c−d; the face 234 says d+R≤20t. Intersect the last two coordinate ranges with their separate opposite-pair and triangle caps. Every integer in the resulting interval is one completion. Standard [Ehrhart lattice counting](https://doi.org/10.1017/S0305004100038266) gives a degree-five polynomial because the vertices are integral and there is a strictly feasible relative-interior point (all coordinates 23/6). Multiplication of the series by (1−z)^6 gives the numerator, and its value at 1 is normalized volume.

```js
function count(t){let n=0;for(let a=0;a<=12*t;a++)for(let b=0;b<=12*t;b++)for(let c=Math.max(0,3*t-a-b);c<=Math.min(12*t,23*t-a-b);c++){const fmax=Math.min(12*t,18*t-a,20*t-b-c),emax=Math.min(12*t,18*t-b,20*t-a-c);if(fmax<0||emax<0)continue;for(let d=0;d<=Math.min(12*t,18*t-c,20*t-a-b,23*t-a-b-c);d++){const R=23*t-a-b-c-d;n+=Math.max(0,Math.min(R,emax)-Math.max(0,R-fmax)+1);}}return n;}
let E=Array.from({length:7},(_,i)=>count(i)),c=[1,-6,15,-20,15,-6,1],h=E.map((v,i)=>c.slice(0,i+1).reduce((s,j,k)=>s+j*E[i-k],0));
if(E.join()!=="1,74598,1836573,12731862,51223359,151997862,371173019")throw Error("counts");
if(h.join()!=="1,74592,1389000,2831374,888837,23142,0")throw Error("numerator");
const sign=(p,q)=>{p=BigInt(p);q=BigInt(q);return Number(h.slice(0,6).reduce((a,b,i)=>a+BigInt(b)*p**BigInt(i)*q**BigInt(5-i),0n)>0n);};
if([[-40,1],[-30,1],[-1,1],[-1,2],[-1,20],[0,1]].map(([p,q])=>sign(p,q)).join()!=="0,1,0,1,0,1")throw Error("roots");
console.log(E,h);
```

This concerns edit inventories, not prime-run occurrence.
