# The factor ten changes the shortest marked Collatz join: gaps 144 and 1440

Compare two actual positive odd histories on the same signed rail (3x+s, s=±1). Require a common endpoint, the same number r of odd steps, and the same total H halvings. Measure the gap of the two starting integers. A moved mark is a difference in their cumulative halving counts after a step; the final mark is fixed at H.

| Gap | Least odd-step length | Least H at that length | Fewest moved marks | Least length with that many moved marks |
|---|---:|---:|---:|---:|
| 144 | 3 | 13 | 2 | 3 |
| 1440 | 4 | 18 | 2 | 6 |

Both rows apply on either signed rail. In particular multiplying the gap by ten costs one step at shortest length, but costs three if only two cumulative marks may move. At gap 1440 the six-step, two-mark optimum uses 21 halvings. These are exact join statements, not universal descent or cycle exclusions. The [closest fifth-split chart](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md) has additional band and adjacency constraints; the witnesses below do not assert them.

## From the number archive to an exact test

The [144 number desk](https://github.com/eliottcassidy2000/numerology/blob/main/144/pascal-inner-order-eight-and-branching-word-equality.md) links the old [mixed 2–3 carry identity](https://github.com/eliottcassidy2000/math/blob/edb11c711941905402d208f65a9a1f6f3d3cd17b/01-canon/theorems/THM-4640-the-repair-algebra-at-minus-one-collisions-are-increasing-two-three-representations-ladders-and-gersonides-carries.md), where 144 occurs as a summand in two equal offsets. Here we measure the *difference* of offsets and keep the terminal and two actual starting labels. The [1440 Vandermonde factorization](https://github.com/eliottcassidy2000/numerology/blob/main/1440/poisson-phase-and-vandermonde.md) singles out 2^5·3²·5. Relative to 144=2^4·3² it supplies one more binary digit but introduces a new odd factor 5. The effect of that factor is tested below; no correspondence with the determinant or with the marked Clebsch automorphism order is assumed. The [144-wrap Petersen readout](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) is a different role for 144: a product-budget count, not the difference of two starts.

## Reduce to a small exact search

For cumulative marks A_i after step i (A_0=0), the backward formula is

    3^r x = 2^H y − s sum_{i=0}^{r−1} 3^(r−1−i) 2^A_i.

With just one moved mark, the gap must be 2^a(2^e−1)/3^(i+1), where a is the smaller mark, e their positive difference and i>=1. Its 2-adic valuation is a. For the two requested gaps this would require 2^e−1=3^(i+3) or 5·3^(i+3). In either case e is even. The coprime odd factors 2^(e/2)−1 and 2^(e/2)+1 differ by two. For a pure power of 3 one factor is 1, giving 1 and 3. With 5 also present, either one factor is 1, or the factors are 5 and a power of 3 (only 3 can differ by two from 5). Neither case has i+3>=4. So one moved mark is impossible even on arbitrarily long words.

For two moved marks at positions i and j=i+k, let their exponent pairs be a and a+d at the first; at the second, the pair in increasing order is a+b and a+b+e. Let sign t=+1 if both increases are in the same history, otherwise −1. Then, immediately from the backward formula,

    gap = 2^a |Z|/3^(j+1),   Z=3^k(2^d−1)+t·2^b(2^e−1).

Here b>=k and a>=i. If the changes oppose, b>=d+k; that inequality also holds when k>=2, since the intervening marks agree. For adjacent same-direction changes it suffices that b+e>=d+k. As b>=1, Z is odd, so a is the 2-adic valuation of the required gap. Divisibility forces 2·3^(k−1)|e, the order of 2 modulo 3^k. In the opposing case the second term has more than 2^k times the first term's magnitude, because b>=d+k and 3^k divides 2^e−1. In either sign case |Z|>2^(b+e−2). In particular k>=4 is impossible: 2^(k+2·3^(k−1)−2)>45·3^(5+k+1) at k=4 and the ratio grows thereafter. With k<=3 and i<=a<=5, |Z|<=45·3^9<2^20, so b+e<=21 and d<=21. The exact surviving two-mark patterns are

    gap    i k a b e  d sign
    144    1 1 4 4 4  1  +
    1440   4 1 5 3 12 4  +

The last changed mark must be followed by at least one more step, proving the lower bounds on length and, in each two-mark optimum, H>=a+b+e+1. For gap 1440, r=4 therefore needs three changed marks. Enumerating only four-step words through H=18 suffices to find the two least-H solutions; the three-step exclusion was independent of H.

```js
const expected={144:"1,1,4,4,4,1,1",1440:"4,1,5,3,12,4,1"};
for(const g of [144,1440]){
 let a=0;while(g%(2**(a+1))===0)a++;
 let result=[];
 for(let i=1;i<=a;i++)for(let k=1;k<=3;k++)
 for(let b=k;b<=21;b++)for(let e=2*3**(k-1);b+e<=21;e+=2*3**(k-1))
 for(let d=1;d<=21;d++)for(let s of [1,-1]){
   if((s<0||k>1)?b<d+k:b+e<d+k)continue;
   const z=3**k*(2**d-1)+s*2**b*(2**e-1);
   if(Math.abs(z)*2**a===g*3**(i+k+1))result.push([i,k,a,b,e,d,s]);
 }
 if(String(result)!==expected[g])throw Error([g,result]);
}
for(let H=4;H<=18;H++){
 const D=new Map(), hit=[];
 for(let a=1;a<H-2;a++)for(let b=a+1;b<H-1;b++)for(let c=b+1;c<H;c++){
   const C=27+9*2**a+3*2**b+2**c;
   D.set(C,[...(D.get(C)||[]),[a,b-a,c-b,H-c]]);
 }
 for(const [C,words] of D)for(const w of words)
 for(const u of D.get(C+81*1440)||[])hit.push([w,u]);
 if(hit.length!==(H===18?2:0))throw Error([H,hit]);
}
```

## Actual odd paths

On the plus rail, the sharp length-three 144 witness is

    16069 → 3013 → 565 → 53         exponents 4,4,5
    15925 → 1493 →  35 → 53         exponents 5,7,1.

The length-four gap-1440 witness is

    229589 →  5381 → 1009 → 757 → 71       exponents 7,4,2,5
    228149 → 21389 → 8021 →  47 → 71       exponents 5,3,9,1.

For only two moved marks at gap 1440, use exponent words (1,1,1,2,3,13) and (1,1,1,6,11,1). Inverting at y=1187 gives starts 3414703 and 3413263 on the plus rail. On the minus rail, invert the three displayed word pairs at y=55,253,1729 respectively; their starts are (16699,16843), (818987,820427), (4973905,4975345). In every case reversing by x=(2^a y−s)/3 gives positive odd integers and therefore exactly the specified valuations. Different last exponents ensure these are first joins.

The next comparison with the live fifth-split work is geometric: ask how much band width these shortest joins consume, and do not substitute an unconstrained merge for a band-adjacent one.

## Next test: neither shortest-budget join fits a narrow band

At the jointly minimal (r,H) in the table the exact infima of max/min across both paths are **4096/9** for gap 144 and **131072/27** for gap 1440, on both rails; neither infimum is attained. Thus the shortest joins from this test cannot be inserted inside either a first-band or a two-band trajectory pair. This statement does not optimize over larger H or longer paths.

Apply the signed inverse at the common terminal y>=3. In the following table the affine numerators for the maximum and minimum have the same denominator (27 in row one, 81 in rows two and three). Within each pair the minimum is the last predecessor in the word ending in one halving.

| Word pair | Plus maximum | Plus minimum | Minus maximum | Minus minimum |
|---|---:|---:|---:|---:|
| 445 / 571 | 8192y−313 | 18y−9 | 8192y+4201 | 18y+9 |
| 6,5,2,5 / 5,1,11,1 | 262144y−14939 | 54y−27 | 262144y+131579 | 54y+27 |
| 7,4,2,5 / 5,3,9,1 | 262144y−15515 | 54y−27 | 262144y+132155 | 54y+27 |

To check the extrema, compute the affine forms successively backward, starting at (D,0) with D=3^r and replacing (p,q) by (2^a p/3,(2^a q−sD)/3). Each form lies between the listed extrema both at y=3 and in slope, which proves the order for y>=3. In all six cases the ratio is strictly above its ratio of slopes. The verified witnesses extend by y increasing by 2·3^r, preserving every integer and oddness test, so the slope ratio is a true, unattained infimum. Keeping the maximum and minimum vertices, rather than just the seed gap, is the analogue of retaining the marked ports in the archived 144-wrap readout.
