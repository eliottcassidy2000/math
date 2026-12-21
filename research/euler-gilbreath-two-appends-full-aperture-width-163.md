# Width 163 suffices over the entire first-append aperture

[Gauss's 163-entry certificate](https://github.com/eliottcassidy2000/math/blob/cd95e9cd6e338689cf7cf2871f2e45ae535ce688/research/gauss-gilbreath-million-two-append-width-163.md) explicitly scans first entering half-gaps x≤77. This restriction can be removed. On the same first million actual prefixes, every *positive* first half-gap in the old exact aperture is safe with every positive second half-gap up to the actual second next gap. The width stays **163**. The proof uses only the first 146 exact entries and binary values past that, as in the original. No assertion about which first gap is prime-realizable or about prime recharge.

## Fold tail lemma

For width l let S=sum(d_i,0≤i<l). For every x≥S, the first l folds are affine with positive slope:
```
y_i(x)=x−sum(d_j,0≤j<i)     (0≤i≤l).
```
Hence every clipped suffix slack 1+sum(y_j,i<j≤l)−y_i is nondecreasing in x on that ray: its slope is l−i−1≥0 for i<l. The clipped total is nondecreasing as well. Checking x=S therefore certifies the whole ray. If S=0 the clipped nonbinary drivers are absent and x=0 serves as a virtual endpoint for the mass test. With a fully read edge, any x>S+1 has final height x−S>1 and is outside the aperture.

The proof on the long edge still assumes the admitted first input has binary bottom, and uses the known binary old tail to exclude all overload candidates past the clipped region. It does not assert the aperture has no holes. The small prime-29 zero-hole exception is still handled by literal folds.

## Reproduction

In the linked 163-entry replay, replace the line setting cap in safe() by:
```js
let cap=0;
for(let i=0;i<l;i++)cap+=A[i];
if(n<=w)cap++;
```
For logical completeness the long-edge branch can scan from x=0 instead of 1 only when cap=0; in the actual direct branches cap>0, checked by adding `if(n>w&&cap===0)throw Error("zero");` before the x-loop. The matching shortcut is independent of x and is left unchanged. The exact replay still returns:
```
best=163, direct=25, maxHot=146
records=[[7743223,146,163,5,69]]
```
The old x=1 width-162 witness applies unchanged. Thus the saving from 209 to 163 comes from retaining the same named first height in its suffix comparison, not from cutting off large hypothetical inputs.
