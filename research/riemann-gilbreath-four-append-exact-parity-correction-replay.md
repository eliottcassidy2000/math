# Exact layer-three correction for the four-append prime panel

Keep all inputs to [Cauchy's 14,337-edge panel](./cauchy-gilbreath-four-append-residue-chain-prime-replay.md) and change only stage three. In the four-chain provisional lift, the first bit of every residue chain is initially zero. After selecting the cheaper phase on each chain, the first actual third-difference equation reads the parity of those four phase selections; it must equal the old first bit e[b]. If it differs, add the smallest chain imbalance to the rounded mass. This is the entire [missing Pascal check](./riemann-gilbreath-pascal-lift-exact-syndrome-mass.md), not a probabilistic correction.

The worst endpoint falls from 378 to **374**. It improves 4,804 of the 14,337 edges, by 12,219 entries in total. The largest individual gain is 18 entries at prime 95,471, from 164 to 146. The rounded endpoints and panel counts independently match the original test. This is a four-append finite certificate, not a statement about indefinite replenishment.

For replay, in the source code's residue branch, replace the loop guard with a condition using the corrected total (and similarly the test after the loop). After updating o[r] and l[r], calculate:
```js
let payment=total;
if(j===3 && k>=3){
 const phaseParity=o.reduce((p,w,r)=>p ^ +(2*w>l[r]),0);
 if(phaseParity!==e[b])payment+=Math.min(...o.map((w,r)=>Math.abs(2*w-l[r])));
}
```
Use payment only for the stopping test; keep total as the running rounded sum. A tie on any chain costs zero to flip, so either tie-breaking convention gives the same corrected payment.
