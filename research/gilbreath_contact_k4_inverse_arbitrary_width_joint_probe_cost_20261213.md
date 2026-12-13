# The arbitrary-width K4 inverse and the exact cost of joint wall probes

[Euler’s zero-block argument](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc) and [Parmenides’s odd restart](https://github.com/eliottcassidy2000/abstract-structures/commit/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f) show that a cap-two strip needs no global cancellation estimate: the first eligible contact already reaches the wall. The marked four-vertex XOR in the inverse, however, works beyond the dyadic-width case.

## Exact contact stencil at every width

Fix width r and a wall parity-zero block [a,h) after an odd reset, with the strip capped at two. Write X_s for the eligible right-contact bit and Y_t for the left height-two flag; use zero for times before the block or unavailable initial contributions. Only s+r<h can be read within this block. By [the first-hit transfer](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02), after shifting the block start to zero the formal generating series satisfy
```
Y(z)=z^r X(z)/(1+z)^r   modulo the block horizon.
```
Indeed the coefficient at k≥r is binom(k−1,r−1) in characteristic two, and every eligible route in this block has the same expiry. Multiply back by (1+z)^r and use Lucas. One actual contact is exactly
```
X_s = XOR of Y_(s+r−j) over all j that are binary submasks of r.
```
When r is a power of two this recovers Euler's two-time formula. At arbitrary width split the operation into the shifts 2^b for the set bits b of r. At each step use the [marked K4 cut XOR](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e): the two input arcs are the present and shifted wall marks, and their joining arc is the output. Iteration gives a cube of the marked operations, while preserving the anchor and before-block zero convention. The unrooted tournament alone cannot replace those reads.

The exact number of independent wall probes is the stencil size, 2^popcount(r) at a sufficiently interior time; at the beginning of a block count only taps on or after the first possible arrival. To see necessity in the abstract cap-two model, launch a zero interior and an all-even prescribed boundary. The transfer is unit lower-triangular after the r-tick delay, so any finite list of left flags beyond that delay is possible, by choosing the right flags successively. No strategy can skip a nonzero stencil coefficient: flipping only that free wall flag changes the answer. This is a query lower bound even with adaptivity, not a lower bound for actual prime-read correlations.

## Shared marked taps can cost much less than separate contacts

Take the parity of two right contacts s and s+d, with d=2^b. Multiplying the inverse by (1+z^d) gives (1+z)^(r+d). Provided all taps are inside the free portion of the same block, the exact number of wall flags for the joint parity is 2^popcount(r+d), by the same independence argument. A run of set bits in r starting at b makes the shared probe bank smaller by the corresponding binary carry. For example r=7 requires eight wall flags for one interior contact, but the XOR of two successive contacts needs just the two endpoints of the r+1=8 stencil. More generally a Pascal family of contacts described by (1+z)^q ends with the stencil (1+z)^(r+q). This is a carry in the time-address register, not in the value stored on an unmarked tournament.

**Scope.** The inverse separates measurement (what the wall can tell about contacts) from exclusion (why the actual prime strip should have no late eligible contacts). A zero joint parity does not exclude two contacts, and a certified binary-looking wall flag does not supply the cap. The proof of the easier Gilbreath wall still needs actual prime information, not just a better decoder.

## Replay
```javascript
const weight=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(let r=1;r<=24;r++)for(let t=0;t<=90;t++){
 const X=Array.from({length:91},(_,j)=>Number((j*j+7*j+r)%11<5));
 const Y=Array(91).fill(0);
 for(let m=0;m<=Full();m++)for(let s=0;s<=m-r;s++)if(((m-s-1)&(r-1))===r-1)Y[m]^=X[s];
 function Full(){return 90}
 if(t+r>90)continue;
 let a=0;
 for(let j=r;;j=(j-1)&r){a^=Y[t+r-j];if(!j)break;}
 if(a!==X[t])throw Error([r,t]);
 for(let b=0;b<5;b++){
  const d=1<<b;if(t+d+r>90)continue;
  let n=0,z=0,s=r+d;
  for(let j=s;;j=(j-1)&s){z^=Y[t+s-j];n++;if(!j)break;}
  if(z!==(X[t]^X[t+d])||n!==(1<<weight(s)))throw Error([r,t,d]);
 }
}
```
