# The Pell chord determines an exact Collatz halving prefix

Write R_n+S_n√2=(3+2√2)^n, n≥1, the primitive octant chord from (R_n,0) to (S_n,S_n). The [Pell seam and marked poset](./littlewood-pell-octant-chord-young-cap-chan-pak-144.md) identify S_n² as the first drop of 4S_n²+1. The seed itself is the next doubled-index radius: 4S_n²+1=R_{2n}. Its whole initial run of equal halving counts is read by the 2-adic order of the chord leg.

Set t=v₂(S_n)=1+v₂(n), and S_n=2^t m with m odd. From R_{2n}, the accelerated positive Collatz map uses **exactly t consecutive exponents 2**, then exponent 3 for odd t or 4 for even t. More explicitly, the first t+1 odd sites, indexed i=0,...,t, are
```
x_i = 1 + 4^(t+1−i)·3^i·m².
```
For 0≤i<t the step is a strict drop of 4^(t−i)·3^i·m². That drop is a square exactly for even i. In particular the initial block has ceil(t/2) square drops, not square sums. Indeed x_i+x_(i+1) is 7·4^(t−i)·3^i·m²+2, never a square modulo 8. At the spill, x_t≡1 mod3; it also has no square-sum mark, since any such edge must use an even exponent, putting both sites at 1 mod3.

The formula follows by applying (3x+1)/4 on the initial block. At x_t, the next numerator is 4(3^(t+1)m²+1). The bracket is 2 or 4 modulo 8 according as t is odd or even. For the dyadic clock, R_n is odd for every n and S_(2n)=2 R_n S_n, so doubling raises v₂(S) by one. At odd n the Pell recurrence or the mod-4 multiplication law gives S_n≡2 mod4. Thus t is exactly 1+v₂(n).

Odd-index radius seeds have the opposite first motion: R_(2n+1)≡3 mod8, so they use one halving and ascend. The Pell radius index therefore distinguishes first descent from first ascent, and the doubled-index addresses encode an unbounded number of exact descending moves. This is a result for a sparse explicit family, not for arbitrary Collatz seeds.

In the 144 rung n=2, R=17 and S=12; R_4=577. The complete prefix is
```
577 → 433 → 325 → 61,   exponents (2,2,4).
```
The first two drops are 144 and 108. The next drop, 264, is outside the constant-exponent block. Thus the [frieze use of 144](./littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md) identifies the first named edge exactly; neither the ten-cell cap nor the tenfold 1440 twist determines the next edge.

## Independent integer replay

```js
let R=1n,S=0n;
for(let n=1;n<=1000;n++){
 [R,S]=[3n*R+4n*S,2n*R+3n*S];
 let t=0,m=S;while(!(m%2n)){m/=2n;t++;}
 let j=n,h=1;while(j%2===0){j/=2;h++;}
 if(t!==h||2n*R*R-1n!==4n*S*S+1n)throw Error(n);
 let x=4n*S*S+1n;
 for(let i=0;i<=t;i++){
  let v=3n*x+1n,z=v,e=0;while(!(z%2n)){z/=2n;e++;}
  if(e!==(i<t?2:(t%2?3:4)))throw Error([n,i]);
  x=z;
 }
}
```
