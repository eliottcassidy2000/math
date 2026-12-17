# Adjacent Krawtchouk charts: a single missing seam, with a sharp prime wheel

Fix r≥2 and put q=r+1. Suppose both width-(2r+1) windows on a strictly increasing tape x_0,...,x_(2r+1) have strict absolute-difference stencil (1−z²)^r, up to overall sign, as in [Ramanujan's all-translation construction](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md). A centered jet here is the sequence of weighted moments at the sites relative to the first site in that window, with the stencil sign normalized.

## The exact shared quantity

The two centered jets recover the two normalized tracks E=(x_(2j)−x_0)_j and O=(x_(2j+1)−x_1)_j, and nothing about the separation h=x_1−x_0. All weights on each track are nonzero, and all sites on it are distinct. Identify each finite signed measure from its full moments by a Vandermonde system on the union of two rival supports; increasing order then labels the sites. With h supplied the whole tape is recovered up to common translation. Conversely a small odd-track shift preserves both centered jets, the strict inequalities of both windows and the interleaving order. After dilation one can take the shifts integral. Fixing both full strict sign profiles restricts h to an open interval: with the profiles fixed, every signed comparison, as well as each interleaving constraint, is an affine strict inequality in h. This is the exact one-dimensional preimage in that chamber, not a claim that only one chamber can occur.

## Which separations are locally admissible for primes?

Use E and O also for their offset residue sets modulo p. If either track covers the whole field, no separation works. Otherwise let A=F_p∖E, B=F_p∖O. A separation h is allowed at p precisely when h is in A−B: a residue outside both translated tracks must have the form a=h+b. This is a difference of the **omitted residue sets**, not a test of either track separately.

Only primes p≤2q matter. For each such p the count is at least max(1,2(p−q)−1), since the [Cauchy–Davenport inequality](https://doi.org/10.1112/jlms/s1-10.37.30) gives min(p,|A|+|B|−1) and |A|,|B|≥max(1,p−q). The CRT gives the exact density as the product of the local counts divided by p, and in particular the sharp lower bound
```
product_{p<=2q} max(1, 2(p-q)-1) / p .
```
For q=4 the local minimum counts at 2,3,5,7 are **1,1,1,5**; exactly **5 of 210** separation phases are admissible in an extremal residue pattern. This does not mean geometrically valid separations are confined to one short arithmetic progression.

To attain all the local bounds at once take A and B to be intervals of size max(1,p−q); their difference interval is short enough not to cover the field for p≤2q. Their complements have at most q residues and can be assigned, with repetitions, to the q entries of either track. The CRT realizes those per-site residue assignments by bounded corrections after arbitrarily large positive dilation of any strict rational all-translation example (clear denominators first). Dilation preserves the comparison signs, and bounded corrections cannot change their strictness for sufficiently large dilation. Normalizing by each track's first site just translates the local allowed separation set and leaves its size intact. The open separation interval can have arbitrarily large length, so any prescribed finite number of admissible separation values can coexist for the same pair of tracks and strict profiles. This proves sharpness on increasing integer tapes with admissible prime constellations, not actual prime realizations.

Under Dickson's conjecture for simultaneous affine prime forms, every eligible integer tape shape of this kind occurs infinitely often as a consecutive-prime run. For each intervening unselected offset choose its own distinct prime larger than the span and impose the CRT class that makes it composite. No chosen divisor then hits a selected endpoint. On that progression the endpoint forms are jointly admissible: at primes dividing the progression modulus they avoid zero by construction, and elsewhere the residue change is a bijection and the original shape is admissible. This cleanly separates the lost seam, the exact wheel, and the remaining prime realization.

## Finite actual check, q=4

Scanning eight consecutive primes with last prime <100,000,000 gives **73** packets whose two width-seven windows are strict and have the indicated stencil up to overall sign. All 73 pairs of centered tracks are distinct, so this particular double-window test gives no actual alias below the cap. The earliest starts at 807817.

```js
const M=100_000_000,c=new Uint8Array(M/2),a=new Int32Array(7),
 b=new Float64Array(7),v=new Int32Array(8);
const pow=Array.from({length:7},(_,i)=>64**i),
 target=1-3*64**2+3*64**4-64**6;
for(let i=3;i*i<M;i+=2)if(!c[i>>1])
 for(let j=i*i;j<M;j+=2*i)c[j>>1]=1;
function test(k){
 for(let j=0;j<7;j++){a[j]=v[k+j];b[j]=pow[j];}
 for(let h=6;h>=1;h--)for(let j=0;j<h;j++){
  const s=Math.sign(a[j+1]-a[j]);if(!s)return false;
  a[j]=s*(a[j+1]-a[j]);b[j]=s*(b[j+1]-b[j]);
 }
 return Math.abs(b[0])===Math.abs(target);
}
let len=0,total=0,first=0,prev=false,seen=new Set();
for(let i=3;i<M;i+=2)if(!c[i>>1]){
 v.copyWithin(0,1);v[7]=i;if(++len<8)continue;
 const u=test(1);
 if(prev&&u){
  total++;first||=v[0];
  seen.add(Array.from({length:6},(_,j)=>v[j+2]-v[j%2]).join(","));
 }
 prev=u;
}
if(total!==73||seen.size!==73||first!==807817)throw Error("census");
```
Single-window sign vectors contain coefficients bounded by the corresponding binomial coefficients, so comparing two packed stencils has coefficient differences of absolute value at most 40. Base 64 precludes carry aliases by a leading-term estimate, and all arithmetic is exactly representable. No bound for unrestricted actual prime gaps or the prime-2 wall follows.
