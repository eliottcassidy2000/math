# Twenty-three fixed parity reads suffice for two whole-test lies

Improve [the 27-read two-moment construction](./gilbreath-row172-two-silent-errors-adaptive-colours-and-field-syndrome.md) and [Euler's 26 unequal-protection reads](./euler-row172-two-lie-fixed-26-unequal-protection.md). Instead of choosing standard coordinates and adding more redundancy, change the coordinates of the two field moments themselves. This is an exact instance of minimizing the information charge by changing the comparison frame.

Use F=F₂[x]/(x^11+x²+1), represent elements by 11-bit integers, and label the 1526 odd primes at most sqrt(U) by integers 1,...,1526. All other primes have label zero. Again the moments are X=sum x and Y=sum x³ over failing prime tests.

Choose the following two separately ordered binary bases of F:
```
X basis: 625,2034,555,372,249,1900,42,1644,27,358,1396
Y basis: 24,34,43,129,143,152,305,335,600,665,1047
```

**Theorem.** The 22 systematic coordinate bits in these bases, plus their total parity, suffice for two total silent whole-test errors or four erasures in the same finite row-172 model.

## Why changing bases removes the extra checks

Any bad support of size at most four contains a nonzero small-prime label, and its field moments are not both zero by the preceding BCH argument.

For a two-failure support there are only two possibilities: one small label x plus a large label zero, or two distinct small labels x,z. In either case X≠0 and Y≠0. Indeed the cube map is a permutation of F because 3 is coprime to 2^11−1. Thus the systematic syndrome has at least two nonzero bits. Its weight could equal two only when X is one X-basis vector and Y is one Y-basis vector. The displayed bases forbid every such pair: for each of the eleven X-basis vectors, enumerate the cubic values arising from the two permitted forms and discard them from the possible Y basis. The intersection of the eleven complements has 25 nonzero field elements and rank eleven. Our chosen Y basis is inside it. Therefore a two-failure support has systematic weight at least three already.

A three-failure support needs supplemental weight at least two. If its nonzero systematic syndrome has weight one, the total parity bit adds another; otherwise it already has sufficient weight. A four-failure support needs only one and the field syndrome supplies it. Supports of size five or more are far enough using only the original whole-test vector. In every case the full transcript distance from reference is at least five.

The 23-bit bank is systematic in each of the two separate field moments; the extra bit is a linear functional of the original prime-test vector. It is independent of the raw test reports, not computed from their corrupted values.

## Exact replay

```js
const F=2048,S=1526;
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>>=1;a<<=1;if(a&2048)a^=2053}return c}
function pow(a,n){let r=1;for(;n;n>>=1,a=mul(a,a))if(n&1)r=mul(r,a);return r}
for(let a=1;a<F;a++)if(pow(a,2047)!==1)throw Error("field");
const cube=Array.from({length:F},(_,i)=>mul(mul(i,i),i));
if(new Set(cube).size!==F)throw Error("cubic permutation");
const BX=[625,2034,555,372,249,1900,42,1644,27,358,1396],BY=[24,34,43,129,143,152,305,335,600,665,1047];
function rank(A){let piv=Array(11).fill(0),r=0;for(let z of A){while(z){let b=31-Math.clz32(z);if(!piv[b]){piv[b]=z;r++;break}z^=piv[b]}}return r}
if(rank(BX)!==11||rank(BY)!==11)throw Error("basis");
let safe=new Uint8Array(F).fill(1);safe[0]=0;
for(let X of BX){if(X<=S)safe[cube[X]]=0;for(let a=1;a<=S;a++){let b=a^X;if(b>a&&b<=S)safe[cube[a]^cube[b]]=0}}
if(safe.reduce((a,b)=>a+b)!==25||BY.some(y=>!safe[y]))throw Error("weight two pair");
const root=Array(F);cube.forEach((v,i)=>root[v]=i);let onlyX=new Set,onlyY=new Set;
for(let a=1;a<=S;a++)for(let b=a+1;b<=S;b++){let c=a^b;if(c>b&&c<=S)onlyY.add(cube[a]^cube[b]^cube[c]);let z=root[cube[a]^cube[b]];if(z>b&&z<=S)onlyX.add(a^b^z)}
if(onlyX.size!==2047||onlyY.size!==2047||onlyX.has(0)||onlyY.has(0))throw Error("triple support census");
```

For perspective, in this label assignment the set of all cubic values from three distinct small labels with X=0 is all 2047 nonzero field elements, and likewise the set of additive values from triples with Y=0. So the final parity bit cannot simply be omitted if the design must handle **every combinatorially possible support of size three** rather than the unknown actual bad-tape subset. That observation establishes a sharp 23-bit bound for this systematic separately based two-moment construction in that stronger support model, not for arbitrary parity banks.

This is the exact arithmetic counterpart to an octad chart switch: neither moment alone loses fewer values, but the right pair of coordinate frames makes the two-error low-weight configurations disjoint. The mark is retained until the joint inequality is checked; after that, a single parity bit closes the proof.
