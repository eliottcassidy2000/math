# A sharp bounded drive for the two-boundary Gilbreath observer

The [two-boundary observer](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) recovers the two edges of a width-k absolute-difference triangle in 2k−2 outputs using rapidly increasing probes. Here are the exact componentwise smallest probes for its **fixed left-minus-right comparison chamber**, with or without specified residues. This is a synthetic observer, not a bound on actual prime gaps or on the unrestricted optimal size of a drive.

Let k≥2, initial state s∈{0,...,H}^k, and at time t update to the adjacent absolute differences of (x_t, old state). Write b_i for the left edge of the triangle of s, starting at b_0=s_1. The right edge e_0,...,e_(k−1) is read before the entering probes influence the output. A driven cell (t,j), with j the 1-based state position, has offset m=t−j≥0. Only cells with m≤k−2 can influence the first 2k−2 outputs, since at least k−j further steps are needed to reach the last cell. Thus only x_1,...,x_(k−1) matter.

## Exact cheapest drive in the specified chamber

Let X(z)=Σ_(m=0)^(k−2) x_(m+1) z^m and put Y=X/(1+z)^k modulo z^(k−1). Define
```
B_m = H binom(k+m,m+1)  if m even,
B_m = 0                 if m odd.
```
The fixed comparison chamber holds for **all** allowed initial states in **all** driven cells of the output cone iff Y_m≥B_m for every m. Thus the unique componentwise smallest drive has X=(1+z)^k Σ B_m z^m, truncated at k−1 coefficients.

More generally, prescribe every x_(m+1) modulo Q for Q≥1. Compute the residues of Y by the same triangular division modulo Q. Round each B_m up to the least integer in that corresponding residue class, and multiply the rounded series by (1+z)^k. This is still componentwise least. If strict positivity is wanted at each gate, round B_m+1 instead. The relevant probes are all less than (H+Q+1)·8^k. This sharpens the previous exp(O(k²)) sufficient construction and complements the [independent binomial-drive upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/b4b1a50a4eb69f8708667706c88fcb8390e076fa/abstract-concepts/gilbreath-two-boundary-binomial-drive-exponential-cap.md) by finding the componentwise least drive in this chamber. In fact the sharp formula gives O((H+Q)(3+2√2)^k) as a simple upper bound.

**Proof.** With signs frozen, let F_j be the power series for values at position j from its first driven time onward. Up to the required precision,
```
F_0=X,    (1+z)F_j=F_(j−1)−b_(j−1),
F_j=X/(1+z)^j−Σ_(i=0)^(j−1)b_i/(1+z)^(j−i).
```
The initial-edge term at offset m has the single sign (−1)^m and magnitude at most H Σ_(i=0)^(j−1) binom(j−i+m−1,m)=H binom(j+m,m+1). Both extremes are realized: the zero state has all b_i zero; the state (H,0,...,0) has every b_i=H. The all-state necessary and sufficient lower bound on [z^m] X/(1+z)^j is therefore this maximum at even m and zero at odd m. At j=k this is exactly Y_m≥B_m. Conversely X/(1+z)^j=(1+z)^(k−j)Y; all coefficients of the multiplier are nonnegative, and its constant coefficient is 1. The bounds at j=k imply all smaller-j bounds. The nonnegative signed values certify the absolute values by induction (ties are harmless). The same argument with strict inequalities gives the strict statement. Residues of Y are forced by those of X; the map back uses nonnegative integer coefficients, so rounding each required coefficient independently really minimizes every input simultaneously. The exponential estimate follows by summing at most 2^k multiplier mass times the maximal B_m+Q, and binom(k+m,m+1)≤2^(2k−2) for m≤k−2. For the sharper bound use the positive series majorant B(z)≤H z^(−1)((1−z)^(−k)−1), plus the rounding majorant Q/(1−z). For 0<z<1, each coefficient up to m=k−2 of the product with (1+z)^k is bounded by its value at z times z^(−k). At z=√2−1 this is O((H+Q)[(1+z)/(z(1−z))]^k), as claimed.

## What the probe recovers

The known output before touch is e_i at time i. In the touched tail the above equation at j=k gives X−(1+z)^k F_k=Σ_(i=0)^(k−1)b_i (1+z)^i modulo z^(k−1). The top entry b_(k−1)=e_(k−1) is already known. Subtract its term. The remaining polynomial has degree ≤k−2 and its coefficients in the shifted monomial basis give every b_i. These transforms have unit diagonal, so this recovery works modulo any Q as long as the absolute-value comparisons use the certified chamber over the integers. It does not say all arbitrary drives have that property. In particular one cannot apply modular inversion directly to the actual prime tape without a sign certificate.

At H=3,k=4 and alternating required parities odd, even, odd, the minimum useful drive in this chamber is (13,52,139); the other three inputs through time 6 are immaterial. Exhaustive checks on all 21,840 states in {0,1,2,3}^k for 2≤k≤7 gave exactly the two-boundary classes under the prescribed alternation. Their counts are 16, 62, 230, 804, 2664, 8384. The following replay checks signs on the actual observed cone and verifies equality of the partitions.

```js
function C(n,k) { let z=1n; for(let a=1;a<=k;a++) z=z*BigInt(n-a+1)/BigInt(a); return z; }
const abs=x=>x<0n?-x:x;
for(let k=2;k<=7;k++){
  const H=3n,x=[],y=[];
  for(let m=0;m<=k-2;m++){
    let bound=m%2===0?H*C(k+m,m+1):0n, sum=0n;
    for(let i=1;i<=m;i++) sum+=C(k,i)*y[m-i];
    y[m]=bound+((BigInt((m+1)%2)-sum-bound)&1n);
    x[m]=sum+y[m];
  }
  let byOut=new Map(),byBoundary=new Map();
  for(let z=0;z<4**k;z++){
    let a=Array.from({length:k},(_,i)=>BigInt((z>>(2*i))&3));
    let row=a.slice(),L=[],R=[];
    while(row.length){L.push(row[0]);R.push(row.at(-1));row=row.slice(1).map((v,i)=>abs(v-row[i]));}
    const out=[a.at(-1)];
    for(let t=1;t<=2*k-2;t++){
      a=a.map((v,i,old)=>{
        let q=(i?old[i-1]:(x[t-1]??0n))-v;
        if(t>=i+1&&t-i-1<=k-2&&q<0n)throw Error("sign");
        return abs(q);
      });
      out.push(a.at(-1));
    }
    const u=out.join(),v=L+"/"+R;
    if(byOut.has(u)&&byOut.get(u)!==v||byBoundary.has(v)&&byBoundary.get(v)!==u)throw Error("partition");
    byOut.set(u,v);byBoundary.set(v,u);
  }
}
```

Three archive comparisons: [moving-boundary ideal conservation](https://github.com/eliottcassidy2000/abstract-structures/blob/e3c4911943d89492c2d0cb036006a29de6125b36/abstract-concepts/gilbreath-moving-boundary-unimodular-gcd-fronts.md) uses a unit extreme coefficient but sign patterns that may change with the tape; the [two-boundary Pascal trace formula](https://github.com/eliottcassidy2000/abstract-structures/blob/e3c4911943d89492c2d0cb036006a29de6125b36/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) motivates prescribing terminal residues by triangular transport but distinguishes a parity certificate from true integer heights; the [Rule 90 inversion quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/e3c4911943d89492c2d0cb036006a29de6125b36/abstract-concepts/rule90-two-leg-inversion-quotient-and-marked-tournaments.md) preserves only the binary prime marks, whereas this observer preserves integral boundary values under the stated drive. The remaining analytic problem is to obtain informative boundaries from actual consecutive-prime inputs, not to construct further synthetic probes.
