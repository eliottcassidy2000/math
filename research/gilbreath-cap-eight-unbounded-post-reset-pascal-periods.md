# Cap eight has arbitrarily long exact wall periods after the fastest possible reset

The [sharp physical reset and immediate departure](https://github.com/eliottcassidy2000/math/blob/869a2c060ddf3aebeabec8cb4fc414253da8f150/research/gilbreath-capped-wall-optimal-physical-reset-and-immediate-departure.md) exhibits period two at cap eight. The [positive-tail pulse construction](https://github.com/eliottcassidy2000/math/blob/bdd047677680ccf1f35c33ecd000af2d8e2bc35d/research/gilbreath-positive-tail-all-cap-sharp-reset-then-reheat-deadline.md) can delay the first departure. Fixed cap eight can do more: the wall returns from its initial maximal uncertainty to 1 after two differences, departs at the very next step, and then has an **arbitrarily large exact period**. The top tail itself is eventually constant.

## A concrete family and its exact period

For any integer j≥1 set K=2^j and use the even top tail
```
4, 2, [K−1 copies of 8], 2, 2, 2, ...
```
Start the odd anchor at any of 1,3,5,7. The first two drivers are 4 and 2, so all four anchors give 1 at depth 2; no single fold can merge all four. Thereafter the wall takes only 1 and 3, rises at depth 3, and has **least period 2K** from depth 2 onward.

Here the depth-one even row, indexed from the first cell to the right of the wall, has height 2 at index 1 and height 6 at indices 2 and K+1, with all other entries zero. At indices ≥2 this is a pure two-source XOR Pascal stencil on heights {0,6}. If the immediate driver at depth a+1 is written 2+2b_a, then b_0=0 and
```
b_(a+1)−b_a ≡ binom(a,0)+binom(a,K−1) (mod 2).
```
Indeed its right sibling is 6 exactly at the odd sums of the two Pascal coefficients, and folding either 2 or 4 around 6 swaps those heights. A zero sibling leaves the driver unchanged. Summing the Pascal identities gives
```
b_a ≡ a+binom(a,K) (mod 2) = bit_0(a) XOR bit_j(a).
```

Put the wall height at depth a+1 equal to 1+2c_a for a≥1. It has c_1=0. Driver 2 sends both 1 and 3 to 1, while driver 4 swaps them. Thus
```
c_(a+1)=b_a(1−c_a).
```
For the periodic extension take c_0=0; this still gives the correct c_1 and all subsequent wall values. The forcing b_a is 2K-periodic, with b_(2K−1)=0, so c_(2K)=0 and the same block repeats. In its first half b_a is the low parity bit, giving c_K=1, whereas c_(2K)=0. Thus the period cannot divide K. Since 2K is a power of two, the exact period is 2K. The first post-reset step uses b_1=1, so it rises immediately. The same initial uncertainty and local reset therefore support periods 4,8,16,... without increasing the cap or adding more interfaces in the eventual constant tail.

The finite model also separates a long wall period from a long forced period in the top tail. This is the opposite observer lesson from the [scalar Pell clock](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md): here a single wall coordinate keeps a large Pascal phase even though the top is constant past its second interface.

## Replay

```js
for(let j=1;j<=9;j++){
 const K=2**j,P=2*K;
 let even=[4,2,...Array(K-1).fill(8),2], w=[1,3,5,7], code=[], c=0;
 for(let d=0;d<4*P;d++){
  if(d>=2){
   const a=d-1,b=(a&1)^((a>>j)&1);
   if(even[0]!==2+2*b||w.some(x=>x!==1+2*c))throw Error([j,d]);
   code.push(c);c=b*(1-c);
  }
  w=w.map(x=>Math.abs(x-even[0]));
  even=even.map((x,i)=>i+1<even.length?Math.abs(x-even[i+1]):0);
 }
 if(code[1]!==1||!code.every((x,i)=>x===code[i%P])||
    code.slice(0,P).every((x,i)=>x===code[i%K]))throw Error('period');
}
```

No assertion is made that this tail consists of gaps between consecutive primes; an arbitrarily long constant run of gap 8 would already hit a mod-3 obstruction. This is a physical capped even tape, not a solution or disproof of Gilbreath on the actual leading prime wall.
