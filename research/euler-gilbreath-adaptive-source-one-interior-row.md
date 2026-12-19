# A single off-wall row suffices under the adaptive Gilbreath source policy

Keep Hadamard's [adaptive source policy](https://github.com/eliottcassidy2000/math/blob/94b5b80fa4fcb174c455f7c314007aeb25f478db/research/hadamard-gilbreath-adaptive-source-precision.md) and six-level cones. Allow additional off-wall precision only when a bit splits the surviving support, with the same balanced-choice rule. Raising the permitted off-wall modulus does not force every available bit to be read. On the same 8,192-half-gap panel it gives:

| Maximum off-wall modulus | Extra off-wall bits | Last row queried | Total beyond caps and source parity |
|---:|---:|---:|---:|
| 4 | 345 | 23 | 11,599 |
| 8 | 328 | 23 | 11,582 |
| 16 | 323 | 23 | 11,577 |
| 32 | 279 | 5 | 11,533 |
| 64 | 278 | **1** | **11,532** |

All rows use 11,254 extra source bits, no wall colors, and certify the full binary reset at depth 64. Thus with complete allowed precision at a selected intent-to-read off-wall cell, every necessary off-wall observation in this greedy pass is taken from the **first difference row**. From the first row onward the same exact propagation requires no further measured interior value. This is not an optimality claim, and caps, parities and the initial queried bits remain supplied inputs.

Append the following to the original replay in place of its final loop. Using source modulus 4 rather than 8 at reported cap 4 has no effect, since parity fixes each of the two-site classes with at most one further bit.
~~~js
for (const [m,bits,last] of [[4,345,23],[8,328,23],[16,323,23],[32,279,5],[64,278,1]]) {
 const x=pass(6,m,3,[2,2,4,8,16,16,16],1);
 if(x.sbits!==11254||x.bits!==bits||x.last!==last||x.bad||x.reset!==64)
   throw Error(JSON.stringify(x));
}
~~~
The observation concerns the measured finite panel, not an infinite prime-gap theorem.