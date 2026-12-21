# A shorter unlabelled weight read for the whole Pascal activation bank

[Weil’s hidden-interaction theorem](./weil-gilbreath-dyadic-mixtures-mobius-and-sharp-hidden-order.md) used nested base-four suffixes to turn every activation label into a distinct total weight of one cyclic window. Keeping just that single weight, without reading its phase or individual locations, the window can be shortened from order 4^r to **order 2^(3r/2)** using nonnested Lucas masks. In particular the full activation total-variation gap in his construction still transfers without loss to a raw length-P window. This is a result about the limiting binary-window mixture, not exact finite high-bit alignment or consecutive primes.

## A four-mask packet

In a 64-cell period, take the Lucas indices 3, 15, 52, 63. In the binary order of active subsets (first mask toggles fastest), the weights are

    0,16,4,12,8,20,10,18,1,15,3,13,7,21,11,17.

All sixteen differ and lie below 32. These are exact: a cell i is in column j exactly when (i & j)=j. For finishing packets of one, two, or three masks we can use respectively (Q=4, labels 3), (Q=16, labels 3,15), (Q=32, labels 3,28,31). Their largest subset weights are 1,4,11, all strictly below Q/2.

## Put the packet through the single corner

Suppose an old bank occupies a period 2^h and its active subset has integer weight w. Extend to a period Q·2^h by leaving the old indices unchanged, which repeats the old word Q times, one per high block. A new packet label j is replaced by (j·2^h)+(2^h−1): its low support is exactly the last address of the old period. Let v be the weight of the active packet and let ε=0 or 1 be the old value at that corner. The actual weight on the joint period is then

    Qw + (1−2ε)v.

Since 0≤v<Q/2, rounding to the nearest multiple of Q recovers w exactly. Decode the old subset, hence ε, and read v from the residual. This is a reversible operation on the measured weight, including v=0. All masks remain unshifted, and a full cyclic window gives the same weight in every phase.

Start with the constant mask at period one. Add a 64-cell packet for every group of four remaining labels and then one of the three finishing packets. For r=1+4q+s with 0≤s≤3 the window power is h=6q+(0,2,4,5)_s. Necessarily h≥r for r≥2, since 2^r distinct weights require at least 2^r possible values and a 2^h-cell binary word has only 2^h+1 possible weights. Hence the construction gets within a factor 3/2 in the exponent of the information-theoretic lower bound. It does not prove that this exponent is optimal. In the limiting model, choose the high guards after choosing these low masks; their activation probabilities are unchanged. Since the same weight decoder applies to both laws, ordinary data processing in both directions gives equality of the full raw-window TV with the marked activation TV.

## Small exact minima for the one-weight observer

For r=2,3,4,5 the least h among unshifted Lucas banks with no subset-weight collision is respectively 2,4,5,6. The upper bounds follow from the packets above (plus the constant). The information bound handles r=2. The following finite enumeration verifies the remaining lower bounds; pruning is exact because a collision among old subsets remains after adding any more masks.

```js
function maximum(h) {
  const N=1<<h;
  const columns=Array.from({length:N},(_,j)=>{
    let x=0n;
    for(let i=0;i<N;i++) if((i&j)===j) x|=1n<<BigInt(i);
    return x;
  });
  const wt=x=>{let count=0;while(x){x&=x-1n;count++;}return count};
  let best=0;
  function visit(j,orbits,r){
    best=Math.max(best,r);
    for(let k=j;k<N;k++){
      const next=[...orbits,...orbits.map(o=>o^columns[k])];
      if(new Set(next.map(wt)).size===next.length) visit(k+1,next,r+1);
    }
  }
  visit(0,[0n],0);
  return best;
}
const got=[2,3,4,5].map(maximum);
if (got.join()!=="2,2,3,4") throw Error(got);
```

This shortening is not a generic Hamming-weight encoding: its two essential ingredients are a measured packet whose values stay strictly inside a half-cell, and a marked corner where the old XOR can change its sign but not its magnitude.
