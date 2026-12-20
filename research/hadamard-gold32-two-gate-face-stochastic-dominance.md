# Two surviving gates: antipodes minimize every detour tail

Extend the [Gold32 Hamming-face distance law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) to m independent fair named comparisons. The two endpoints are independent and uniform. In coordinate j their face is free if the endpoint bits disagree, otherwise fixed to their common bit. Thus each coordinate is free with probability 1/2, fixed zero or one with probability 1/4 each, independently. For two available gates at Hamming separation d, the detour J is twice the distance from the closer gate to the face.

**Increasing d improves J in stochastic order.** Hence opposite corners give the unique best type of pair, up to cube symmetry. They minimize all increasing loss functions, and strictly minimize mean and probability of any detour. This is stronger than comparing worst-case distances.

To prove the order, change a single coordinate in which the gates agree so that they differ. Conditional on both accumulated distances A,B in the other coordinates, an agreeing coordinate increments the minimum by one with probability 1/4. A differing coordinate increments it with probability 1/4 when A ≠ B, because only a mismatch with the currently closer gate can raise the minimum. When A=B it cannot increment the minimum at all. The event A=B has positive probability (all other coordinates free), and the unconditional numerical law depends only on d.

In exact terms,

    J/2 = U + min(V,W),

where U is an independent Binomial(m−d,1/4), and V,W are the first two counts of a multinomial with d trials and probabilities 1/4,1/4,1/2. In particular,

    P(J>0) = 1 − 2(3/4)^m + (3/4)^(m−d)(1/2)^d,
    E[J] = m/2 − d binom(2d,d)/4^d,
    maximum J = 2(m−ceil(d/2)).

For the probability use inclusion-exclusion on compatibility with the two gates. For the mean use min(V,W)=(V+W−|V−W|)/2. The lazy walk D=V−W increments by −1,0,1 with probabilities 1/4,1/2,1/4; its probability of zero after j steps is binom(2j,j)/4^j, since it is half of a simple walk after 2j steps. The expected absolute value increases by half that probability each step; summing by the central-binomial recurrence gives E|D|=d binom(2d,d)/4^d. The worst face sets all repeated coordinates against the gates and distributes the distinguishing fixed coordinates as evenly as possible.

The published Gold32 square is m=2: take d=1 or 2 to recover detour chances 1/4 or 1/8 (144 or 72 of 576), and the same maximum of two swaps. For general m this is a model with independent endpoint bits, not an assertion of new elliptic examples.

```js
console.log((()=>{

const bin=(n,k)=>{let x=1;for(let j=0;j<k;j++)x=x*(n-j)/(j+1);return x};
let audits=0;
for(let m=1;m<=7;m++)for(let d=0;d<=m;d++){
 let v=0,zero=0,worst=0,total=4**m;
 for(let x=0;x<total;x++){let z=x,b=0,c=0;
  for(let j=0;j<m;j++){let s=z%4;z=Math.floor(z/4);if(s===3)b++;if(s===(j<d?0:3))c++;}
  let J=2*Math.min(b,c);v+=J;zero+=Number(J===0);worst=Math.max(worst,J);
 }
 if(v!==total*(m/2-d*bin(2*d,d)/4**d)||total-zero!==total*(1-2*(3/4)**m+(3/4)**(m-d)*(1/2)**d)||worst!==2*(m-Math.ceil(d/2)))throw Error("audit");
 audits++;
}
return audits;
})());
```
