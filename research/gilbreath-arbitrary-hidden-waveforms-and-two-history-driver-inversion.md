# A stationary Gilbreath observer can hide any binary waveform

Extend the [cap-eight hidden-period construction](https://github.com/eliottcassidy2000/math/blob/d63dd98a688f5f53bd5976589c05f1b2f8ebfea7/research/gilbreath-cap-eight-arbitrary-hidden-clock-sharp-threshold.md) and the [two-history dyadic observer result](https://github.com/eliottcassidy2000/math/blob/08b4b284ef9badecdffbee2c2b764568f337b100/research/gilbreath-two-wall-observers-and-sharp-hidden-dyadic-period.md). Prescribing a least period is weaker than prescribing the actual waveform. On positive top entries 2 and 8, **every** binary time sequence with its first bit zero can be synthesized, while another wall history stays 3 and a third history gives the bitwise complement. The exact top tape is unique in this model with its first even entry fixed at 2.

## Synthesis, including aperiodic signals

Use odd anchors 1,5,7 followed by the same even top a_(n+1)=2+6b_n, n≥0, and fix b_0=0. After the first row the anchor values are 1,3,5. Define β_j=b_j+b_(j−1) over F2 for j≥1 and β_0=0. The interior in that row is 6β_j. Absolute differences on the alphabet {0,6} are XOR after dividing by six. Thus at later time t counted from that row, the anchor that starts at 1 is 1+4e_t, where the accumulated exchange bit is

    e_t = ∑_(j=0)^t binom(t,j) β_j    over F2.

The other anchors give 3 and 5−4e_t, respectively. This follows from the Pascal formula for the driver and the hockey-stick sum for its accumulated bit. The binomial matrix is its own inverse over F2: its squared entry is binom(n,j)2^(n−j), zero off its diagonal and one on it. Thus arbitrary e with e_0=0 specifies unique β and then b by prefix XOR. This is exact on a one-sided infinite tape and on each finite prefix separately.

An explicit aperiodic signal is the Thue–Morse bit e_t=popcount(t) mod 2. Lucas makes it the sum of binom(t,2^j) mod 2. Thus its synthesized top simply switches between 2 and 8 at indices 2^j (zero-based from the first even entry), and the anchor at 3 never moves. This does not use a forced merger or assume such a top is a consecutive-prime sequence.

## Exact finite-state transfer and a period mismatch

Write E(z), B(z) for the ordinary generating series of e and b over F2. With Z=z/(1+z),

    B(z) = (1+z)^(-2) E(Z).

One factor of (1+z)^(-1) is the binomial transform; the other is prefix XOR. The transform is invertible by the same substitution, so the top is eventually periodic iff the outer wall bit is eventually periodic. Over F2 a series is rational iff its coefficient stream is eventually periodic: the forward implication follows from finite-state linear recurrence and the reverse from summing the repeating block.

For a reduced rational B=U/Q with Q(0)=1, the least eventual top period is the smallest L≥1 with Q dividing 1+z^L (period one if Q=1). The polynomial part of U/Q gives exactly the finite edit before the purely periodic proper fraction. This is a period calculation, not a transfer of equality between input and output clocks. For example, set e_t=1 precisely at t≡1 mod 5. Then E=z/(1+z^5), B=(z+z³)/(1+z+z⁴), and the repeating top block has length 15:

    2,8,8,2,2,8,2,2,2,8,8,8,8,2,8.

Its outside wall has period five, the center period one.

## Exact reconstruction without periodicity

The two-history result is stronger than period observation and does not need a cap or eventual periodicity. If distinct wall values x,y at any step become x′,y′ under the same driver d, then

    d = (x²−y²−(x′)²+(y′)²)/(2(x−y)).

This is subtraction of the two squared distance equations. It still holds for the last step where the two histories merge, but cannot read beyond that merger using only the merged histories. Thus any two histories that never merge recover the *entire* driver tape, not merely its clock. One history cannot do so: the stationary anchor above hides even aperiodic signals. On the 2/8 carrier the recovered binary driver also gives the whole top tape exactly by triangular Pascal inversion and the marked initial entry. No assertion of top recovery on arbitrary capped alphabets follows.

## Replay
```js
const ck=x=>{if(!x)throw Error("clock replay failed")};
function compile(e){
 let b=0;return e.map((_,i)=>{let t=0;for(let j=0;j<=i;j++)if((i&j)===j)t^=e[j];b^=t;return 2+6*b;});
}
function walls(a,u){
 let out=[];let v=[u,...a];
 while(v.length>1){v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));out.push(v[0]);}return out;
}
for(let n=1;n<=11;n++)for(let w=0;w<2**(n-1);w++){
 const e=Array.from({length:n},(_,i)=>i?(w>>(i-1))&1:0);
 const a=compile(e),x=walls(a,1),y=walls(a,7),m=walls(a,5);
 for(let i=0;i<n;i++){ck(x[i]===1+4*e[i]&&y[i]===5-4*e[i]&&m[i]===3);
  if(i+1<n){const d=(x[i]**2-y[i]**2-x[i+1]**2+y[i+1]**2)/(2*(x[i]-y[i]));
   ck(d===6*(e[i]^e[i+1]));}
 }
}
const ep=Array.from({length:90},(_,i)=>Number(i%5===1));
const a=compile(ep);ck(a.slice(0,15).join()==="2,8,8,2,2,8,2,2,2,8,8,8,8,2,8");
ck(a.every((x,i)=>x===a[i%15])&&Array.from({length:14},(_,i)=>i+1).every(n=>a.some((x,i)=>x!==a[(i+n)%a.length])));
const tm=Array.from({length:128},(_,i)=>i.toString(2).replace(/0/g,"").length%2);
const at=compile(tm);
for(let i=1;i<at.length;i++)ck((at[i]!==at[i-1])===((i&(i-1))===0));
ck(walls(at,1).every((x,i)=>x===1+4*tm[i]));
console.log("2047 finite waveforms, temporal 5/spatial 15, and Thue–Morse pass");
```
