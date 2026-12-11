# Positive traces read the bare Rule 30 clock modulo 262144

The bare single-seed n+2 tournament intrinsically reads chronological residues **modulo 262144 up to finitely many vertices**, and fixes every vertex 0–47 and also vertex 50. This extends [Euclid's exact mod-256 reconstruction with fixed vertices 0–23](https://github.com/eliottcassidy2000/math/commit/d9d98fc0fda5bac1fa2c043619bb1fdc5d19d510). The cofinite qualification matters for the remaining holes; full rigidity is not asserted.

## A positive trace eliminates the infinite search

When a clock class C is known up to finite error, compare out-neighborhoods inside C modulo finite differences. This defines an invariant equivalence relation, independent of the error. If C represents j≡t+1 mod P for 0≤t<P, equality means exactly equality of B_(t+kP)(i) along the full progression k≥0. For any finite pair, the right register on its containing prefix is a finite triangular permutation, so every disagreement repeats arbitrarily late.

If a fixed anchor a has B_t(a)=1, its entire equivalence class is contained in i≤2t: larger addresses have not yet been reached by the single seed at time t, and their zero at that time repeats. There is no need to solve the far-left rim or scan the tail for candidate pairs. Rule out unwanted candidates with a witness and check every survivor over the common prefix period. The right-prefix periods are powers of two: an added coordinate either returns when the lower prefix returns, or toggles and needs exactly one more lap. Thus their least common multiple with P is their maximum.

The mod-256 colors are already known **exactly** from Euclid, and every class used here has the cutoff 2t<256. Each new label is therefore fixed by its old exact residue inside an invariant finite class containing a fixed anchor. After each batch, the outgoing-arc signature of the newly fixed vertices is exactly a right-prefix bit signature for j beyond the last anchor. The same graph-defined sets yield the new phase classes up to finite differences. If two signatures in one complete prefix period never collide across a modulus Q, those cofinite Q-phase classes become available for the next step.

## Chain of certificates

Rows below list input modulus, then [readable modulus, complete prefix period, distinct signatures], then the list of [t, fixed anchor, newly fixed label] steps.
```json
[256,[1024,2048,1532],[[15,0,26],[29,26,25],[33,26,24],[51,24,28]]]
[1024,[8192,8192,8192],[[14,28,27],[15,27,30],[16,0,31],[17,30,29],[18,0,32],[21,30,33],[40,0,35],[24,35,34]]]
[8192,[32768,131072,61386],[[21,0,38],[25,38,36],[29,38,37],[66,38,42]]]
[32768,[131072,262144,245594],[[20,0,40],[24,40,39],[30,42,41],[38,40,46],[43,0,45],[57,41,47]]]
[131072,[262144,1048576,491650],[[22,0,44],[23,45,43],[29,0,50]]]
```
For example the source at t=15, using mod 256, has equality class {0,1,2,3,4,5,6,9,10,11,12,13,15,18,20,21,26}. This fixes 26 without a far-rim argument. The mod-8192 read is exact on all vertices because that stage has the complete initial prefix 0–35; later reads are asserted cofinite.

### Exact replay

The first 32 phase samples only reject candidates; every survivor must pass the complete joint-period check to be accepted. The replay uses the relative size of periods rather than assuming the coarse clock is already exact at unnamed head vertices.
```javascript
// Execute as the body of a nullary function.
undefined
```
