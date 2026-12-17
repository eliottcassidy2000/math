# The 8191 read-degree ladder already stalls at 4915 and at 6553

For the [marked 195-to-five Pell trace board](https://github.com/eliottcassidy2000/math/blob/38845049c612bc1f682ea52b135f26221f28a088/research/collatz-8191-exact-trace-compression-all-precisions-newton-ledger.md), the degree on raw inputs is exactly 39 times the degree on the five trace disks. The [verified linear formula through precision 100](https://github.com/eliottcassidy2000/math/blob/e3d4919f085e2213e844afd29aa152cdb0cda47a/research/hardy-collatz-8191-higher-precision-three-label-degree-ladder.md) already breaks **below** the factorial wall p=8191. Here are two exact consecutive equalities:

| Required output values | Exponents r in modulus 8191^r | Exact trace degree | Exact raw degree |
|---|---:|---:|---:|
| Three labels distinct mod 8191, free to choose | 4915 and 4916 | 24573 | 958347 |
| The three fixed digits 4,9,19 | 6553 and 6554 | 32764 | 1277796 |

At the second rung of each row the naive continuation of the old linear formula costs 195 more raw degrees. We do not assert that these are the earliest deviations anywhere in the untested intervals.

## Mod-p constraint and p-adic lift

For 1≤r≤p, let M be the monic product of the five trace-node factors. A polynomial mod p^r that is constant on each full disk has vanishing weighted derivatives p^j Hasse_j mod p^r for 1≤j<r, by the unit Vandermonde on disk inputs a_i+pt, t=0,…,r−1. Its reduction mod p is therefore the unique order-r Hermite remainder modulo M^r. If h is a polynomial giving the desired labels on the five trace nodes mod p, that remainder is **h^p mod M^r**: Frobenius preserves the node values and annihilates all lower positive Hasse derivatives.

For lifting, after an initial mod-p solution of the required jets, at p-adic correction level e≥1 the residual prescribes orders j<r−e on those same five nodes. An ordinary Hermite correction of degree at most 5(r−e)−1 suffices. It is multiplied by p^e and does not undo any previous digit. For free labels, the e-th digit of each label can be changed at that correction by adding the corresponding Hermite indicator. Only distinctness of the three mod-p labels is required.

### Free labels: a single reciprocal coefficient closes both rungs

The mod-p space of trace polynomials constant on the three groups has basis 1, one cubic C, and one quartic Q. This follows by interpolation on the five distinct nodes: the multiplicity groups are {6411,2392}, {2263,714}, {4602}. A quadratic constant on both pairs would have to have the same axis at both pair midpoints, which are different. A cubic exists from the dimension argument; it is the unique nonconstant direction modulo constants whose degree is at most three. The replay checks the known normalization (0,1,7797).

Take r=4915, so deg M^r=24575. C^p already has degree 3p=24573, strictly below that bound. In Q^p the only monomial above the bound is its leading monomial of degree 4p=32764. The coefficient of z^24574 in its monic remainder, up to the nonzero leading coefficient of Q, is

    [t^8190] (1+2568t²+1812t⁴+1571t⁵)^(-4915) = 6036 mod 8191.

Indeed reversing M^4915 gives the displayed power; the first omitted term in the reciprocal series after polynomial division is exactly the top coefficient of the remainder. The elementary recurrence in the replay gives the nonzero result with just five prior terms per coefficient. Thus any nonzero quartic contrast would have Hermite degree 24574, and the least distinct-label Hermite degree at r=4915 is exactly 24573. Corrections for r=4915 have lower degree, proving the first equality over the ring.

At r=4916, C^p still supplies the initial degree 24573. Any putative degree <24573 has mod-p derivative of degree below 5(r−1)=24575, despite the derivative vanishing to multiplicity at least r−1 on each of the five nodes. Its derivative would be identically zero, so its reduction is a polynomial in z^p. The three distinct labels cannot be represented by a polynomial of degree at most two on the nodes. This gives the lower bound. The e=1 correction nominally costs degree 24574, but the nonzero reciprocal coefficient just established gives an available quartic-indicator contrast in the first higher output digit with a nonzero coefficient at exactly 24574. Choose that digit to cancel the top correction coefficient. All later corrections have degree at most 24569. The exact degree stays 24573.

### Fixed labels: the first pair of Frobenius rungs

The actual labels (4,9,19) have mod-p interpolant of degree four. At r=6553 and 6554, its p-th power has degree 32764<5r and is therefore the unique Hermite reduction, giving the lower bound. Corrections at both rungs cost at most 32764 and leave the initial output labels fixed in the ring. This proves the fixed-label plateau with no choice of output digit.

## Exact small replay

```js
const p=8191, groups=[[6411,0],[2392,0],[2263,1],[714,1],[4602,2]];
const m=x=>(x%p+p)%p,I=[0,1];
for(let n=2;n<p;n++)I[n]=m(-Math.floor(p/n)*I[p%n]);
const mul=(A,B)=>{let C=Array(A.length+B.length-1).fill(0);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=m(C[i+j]+A[i]*B[j]);return C;};
let F=[1];for(const [a] of groups)F=mul(F,[m(-a),1]);
if(F.join()!=="1571,1812,0,2568,0,1")throw Error("board");
function interpolate(L){const a=Array(5).fill(0);for(const [x,g] of groups){
 let f=[1],q=1;for(const [y] of groups)if(x!==y){f=mul(f,[m(-y),1]);q=m(q*(x-y));}
 for(let i=0;i<5;i++)a[i]=m(a[i]+L[g]*I[q]*f[i]);
}return a;}
const C=interpolate([0,1,7797]),Q=interpolate([4,9,19]);
if(C[4]||!C[3]||!Q[4])throw Error("contrast degrees");
const r=4915,Frev=[...F].reverse(),B=[1];
for(let n=1;n<p;n++){
 let v=0;for(let k=1;k<=Math.min(n,5);k++)v=m(v+(n+(r-1)*k)*Frev[k]*B[n-k]);
 B[n]=m(-v*I[n]);
}
if(B[p-1]!==6036||3*p*39!==958347||4*p*39!==1277796)throw Error("plateau");
```

This is an exact interpolation result on the marked Pell readout. Frobenius is used here in the ordinary coefficient field; there is no new claim about Collatz descent or an absolute-shtuka construction.
