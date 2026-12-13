# Neutral zero folds: exact cap-two clock and the four-column obstruction to doubling

We number a strip outward from its zero right boundary, so its map is `T(x)_i=|x_i-x_(i-1)|` with x_0=0. Let μ be the first cyclic time and λ the least eventual period of a starting state. The largest minimal representative of a zero-run length is μ+λ−1. This sharpens the [neutral compression lemma](https://github.com/eliottcassidy2000/math/blob/8ec39b25c9d509793866bd520330cb27512ea6a0/research/hardy_gilbreath_neutral_run_compression_20261213.md). It is a result about a controlled finite strip, not about zero runs in the prime triangle.

## Cap two, every width: exact sharp bound

At cap 2 a height 2 at depth t requires all top sites of its cone to be even. Induct through its height-two parent: that parent's cone is even, and the sibling's parity equation has coefficient one on the one new endpoint. Conversely, a cone with all inputs even is simply the 0/2 version of Pascal XOR.

If there is no 1 initially, the whole strip is scaled binary. Otherwise let k be the first 1 counting from the boundary. The right bank i<k stays in {0,2}; every site i≥k is binary at all t≥r−k, since its input cone then includes k. At the join on that tail, the right driver is 0 or 2. If it is 2, the binary neighbor has to be 1 (else its next value would be 2). Thus the neighbor's actual update is always the same as with a zero boundary. The tail splits into two autonomous Pascal systems. Therefore μ≤r−1 and λ divides P, the least power of two ≥r.

The state (1,2,0,...,0), for r≥2, has a 2 on the far rim at depth r−2: its cone omits the first 1 and contains the initial 2 at its endpoint, with Pascal coefficient one. At r−1 it is all binary and has first bit 1, so the nilpotency index of the spatial shift on this state is exactly r. Since (I+shift)^(2^e)=I+shift^(2^e), its least period is P. In particular the sharp universal zero-run representative length is **r+P−2**, valid also at r=1.

## Width four, all caps: period at most four

The first column is constant, say a. The second eventually alternates p,q with p+q=a, or is constant (including the a=0 case). By the one-dimensional fold lemma the third column eventually has period at most four. If its period divides two, the fourth can at most double it. Otherwise compare the two third-column states two ticks apart. Their distance must be preserved through both folds, and their order reverses, so exactly one of the two folds is reflective. After rotating phases let the first fold be the non-reflective subtraction by p. The third-column driving word around its cycle is then
```
(A, A−p, C, C−p),  where A+C=a and A,C≥p.
```
Write this word as y_0,...,y_3, and suppose the fourth column doubles. The two fourth-column states four ticks apart would then be swapped by the four-fold return, each intermediate fold preserving their positive separation. Their midpoint M_t has period four, with M_t>y_t for a nonreflective subtraction and M_t<y_t for a reflection; equality is impossible because the two distinct inputs cannot straddle the fold. Each M_t is positive.

An odd number of reflections is required. With one, rotate that reflection to the first step. Then 2M_0=y_0−y_1−y_2−y_3>0. But every y_i is at most half the sum: the total is 2(a−p) and A,C≤a−p.

With three, rotate the only nonreflective subtraction to the first step. The recurrence gives
```
2M_1=y_1+y_3−y_0−y_2,
2M_3=y_2+y_3−y_0−y_1.
```
In the two rotations starting at A or C the first expression is −2p≤0. In the other two rotations the second expression is zero. This contradicts positive midpoint and proves the period bound. This uses the actual ordered four-fold word; its XOR parity alone would not suffice.

## Exact finite compression, and a larger-width hostile

At cap 5, width 4, the sharp universal bound is **12** zero ticks, not 42. The 1,296 states have least periods 1,2,4 in counts 13,160,1123. The largest transient is 9. The boundary-first state (5,4,5,0) has μ=9, λ=4, so there is an unrepeated state at tick 12. No larger representative is needed. At cap 8 and width 6 the state (8,0,0,7,2,0) is on a genuine 16-cycle from time 0. The Pascal bound would have been 8, so simply extending the cap-two period clock is false.

For every H≥2, (1,0,H,2) has exact μ=2H−1 and λ=4, giving an all-cap width-four lower bound 2H+2. Indeed the third height is H−j at times 2j and 2j+1 until it vanishes. The fourth height at even times is 2 while the repeated pairs have height at least 2, since each such fold pair fixes 2. At time 2H−2 that height is still 2. One tick later the state is (1,1,1,1), binary with first height 1. Finite exhaustive checks suggest the lower bound is sharp at width four for H≥4; only the stated cap-five equality and general period result are needed here.

```js
function zeroStep(a){
 return a.map((v,i)=>Math.abs(v-(a[i-1]??0)));
}
function orbit(a){
 const seen=new Map();
 let t=0,key=a.join(',');
 while(!seen.has(key)){
  seen.set(key,t++);
  a=zeroStep(a);
  key=a.join(',');
 }
 const mu=seen.get(key);
 return [mu,t-mu];
}
let histogram={}, severe=0, M=0,muMax=0;
for(let a=0;a<=5;a++)for(let b=0;b<=5;b++)for(let c=0;c<=5;c++)for(let d=0;d<=5;d++){
 const [mu,p]=orbit([a,b,c,d]);
 histogram[p]=(histogram[p]??0)+1;
 M=Math.max(M,mu+p-1);muMax=Math.max(muMax,mu);
 severe+=+(mu+p-1===12);
}
if(M!==12||muMax!==9||histogram[1]!==13||histogram[2]!==160||histogram[4]!==1123)throw Error(M);
if(String(orbit([5,4,5,0]))!=='9,4'||String(orbit([8,0,0,7,2,0]))!=='0,16')throw Error('witness');
```
