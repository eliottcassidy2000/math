# Exact zero-flat pure-carry depths through order ten

Extend the [zero-flat depth census and odd-first amplifier](https://github.com/eliottcassidy2000/math/blob/36e0580c51c699026a2b50f3c2b873efce48ee90/research/gilbreath_pure_gate_minimal_depths_and_odd_prefix_extension_20261214.md). For r=8,9,10 the exact minimum depth is **512, 1024, 2048**, respectively. These are minima because a zero flat term for weight-two source needs at least r+1 binary carries in the full run, which cannot fit below depth 2^(r+1). The new finite data are the sequences attaining that bound. In addition, an order-ten odd-first seed at depth 2050 tightens the all-order upper ratio to 513/512.

Write a sequence as r+1 rail increments, with the named comparison gates at the joins; put a weight-two source at the terminal address. A consecutive run merging ℓ increments must have valuation at least ℓ whenever ℓ≥2, and each individual increment must be an odd-binomial segment. This guarantees zero with any proper subset of switches and 2^(r+1) with all r switches, modulo 2^(r+2).

```
8:  [[16,12],[8,48],[64,12],[38,0],[0,55],[17,32],[32,26],[64,34],[6,48]]
9:  [[64,60],[104,2],[66,13],[1,152],[16,34],[64,24],[124,130],[40,2],[0,88],[8,32]]
10: [[50,140],[2,8],[2,100],[188,257],[7,0],[512,252],[36,2],[130,56],[16,162],[64,34],[30,0]]
odd-first 10: [[0,1],[254,257],[0,78],[24,32],[99,8],[33,384],[160,7],[177,0],[136,112],[64,0],[0,224]]
```

The odd-first seed has first duration one. The existing amplifier doubles each rail, adds one to the x coordinate of the old first segment, and prepends (0,1). Old subruns keep their valuations; a subrun containing the new initial segment gains a low carry, and a two-segment prefix gains a second carry because the old first duration was odd. Thus iteration gives
```
2^(r+1) ≤ minimum depth ≤ (513/512)·2^(r+1) − 2    for r≥10.
```
We are not claiming the optimal asymptotic ratio or that the lower bound is attained above order ten. The witness at depth 2050 is at the first *possible* odd-first depth by the [odd-end power barrier](https://github.com/eliottcassidy2000/math/blob/ffff4a22ca463fd1eba03362aecffade5b8b4193/research/heraclitus_gilbreath_zero_flat_carry_seed_odd_end_power_barrier_20261214.md).

## Replay without the search

The witnesses were found by random local search at the theoretical lower bound. Their acceptance requires no random computation: for each subset of gates, merge across all omitted joins, count binary carries by popcount, and compare the coefficient valuation to the required digit. The replay covered all subsets of the four displayed seeds and of four successive amplifications through order 14 (33,536 subset checks). Here is the verifier:
```js
function verify(A) {
 const r=A.length-1, pc=n=>n.toString(2).replaceAll("0","").length;
 for(let m=0;m<2**r;m++){
  let x=0,y=0,c=0;
  for(let j=0;j<=r;j++){
   x+=A[j][0]; y+=A[j][1];
   if(j===r || (m>>j&1)){
    c+=pc(x)+pc(y)-pc(x+y); x=y=0;
   }
  }
  const v=1+pc(m)+c;
  if(m===2**r-1 ? v!==r+1 : v<r+2) throw Error([r,m,v]);
 }
 return A.reduce((s,[x,y])=>s+x+y,0);
}
```
The carry lower bound and a successful replay prove each stated finite minimum. None of these charts is asserted to arise on consecutive primes or the prime-2 wall.
