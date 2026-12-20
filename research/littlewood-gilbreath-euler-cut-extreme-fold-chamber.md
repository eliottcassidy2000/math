# The hot Euler cut is stable on an entire chamber

For the [adjacent full-Euler prime windows](https://github.com/eliottcassidy2000/math/blob/551738f1659fcb9806286eb154a835cfae2b915b/research/littlewood-gilbreath-full-euler-cyclic-cut-hot-apex.md), fix their shared 38 half-gaps. Let x replace the removed/added half-gap (the actual primes have x=8 on both sides). If A(x) is the apex after prepending x and B(x) after appending x, the exact law for every nonnegative integer x≤42 is

    A(x) = x mod 2,       B(x) = 12 + (x mod 2).

This common chamber is maximal as an initial interval: at x=43 the right apex is 11, not 13. For x in the chamber of the same parity as the real endpoint (even x), changing the endpoint is a synthetic lift that keeps all binary labels intact. It does not assert that the edited prime intervals actually occur. The actual endpoints are genuine, and changing the cut keeps both the half-gap multiset and its cyclic order.

The exact explanation is one-sided. At interior row j, the shared triangle is unchanged when x is attached. The only extra cell lies at the new extreme, and its next value is |y-h_j|, where h_j is the corresponding extreme of the fixed core row. Thus each apex is a composition of 38 elementary folds. For arbitrary core, these maps are 1-Lipschitz, in accord with parity (they take integer inputs to consecutive integers as x advances), and agree with x minus the sum of their fold constants for x at least that sum. A full integer profile therefore needs only the finite interval below that sum, without simulating a fresh triangle for each x.

Replay using either the core from the linked paper or the two derived fold lists:
~~~js
const L=[27,24,17,11,11,9,6,4,4,4,3,2,1,1,13,12,0,0,4,2,0,2,14,13,2,1,1,0,1,0,5,4,1,1,2,2,0,0];
const R=[9,4,6,4,4,3,1,0,2,1,1,1,1,1,0,1,0,1,0,0,0,0,1,23,0,0,0,2,1,0,1,3,0,1,0,2,0,0];
const F=(a,x)=>a.reduce((y,h)=>Math.abs(y-h),x);
for(let x=0;x<=42;x++)
  if(F(L,x)!==(x&1)||F(R,x)!==12+(x&1))throw Error(x);
if(F(R,43)!==11)throw Error("not the claimed endpoint");
~~~

The right chain's fold at constant 23 is where a small edge read can return as a large integer contribution; terminal comparison parity does not bound that fold constant. The chamber gives a specific reason the disparity is not due to fine tuning the common endpoint.
