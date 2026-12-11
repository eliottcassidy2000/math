# Which single harmonics can read a stable Schur inventory?

In the cyclic Schur model, circumference is n and stable winding is r ≤ min(k,n−k). Stride s has order d = n/gcd(n,s); zero stride has order 1. A common twist only changes the sum of its roots by a fixed phase. Two integer inventories agree at one primitive d-th root exactly when they agree at every primitive d-th root, by the cyclotomic factor test.

**Results.** For any order d, one trace of that order fails at every stable r ≥ d with r ≥ 2. If d is a prime power it is injective for r < d, so this onset is sharp. At the balanced stable edge r = floor(n/2) ≥ 2, **some single harmonic is injective if and only if the primitive harmonic is injective**. The 30-cycle has a switch: order 15 alone works at winding 13 or 14 when the primitive trace fails, but at 15 no single harmonic works.

## Exact onset for prime-power orders

Use integer Maya coordinates j = λᵢ−i, with the filled negative half-line as ground. For partitions of r, the signed difference Dⱼ lies in {0,1,−1}, is supported in [−r,r−1], has zero mass and zero first moment, and has total support cost Σ|j+1/2| ≤ 2r over the nonzero sites. These are the Fermi bookkeeping facts used by [Gauss](https://github.com/eliottcassidy2000/math/commit/a84168b027ded1278a5c640903732f0b1214427b) and [Euclid](https://github.com/eliottcassidy2000/math/commit/439667cf4c12aa0ebcc4a3e2be9a9b15497670da). Here the stride order can be smaller than the circumference; the original support need not fit inside one stride period.

For a hook of size r and leg length ℓ in [0,r−1], the change from ground is z^(−ℓ−1)(z^r−1). If r = d ≥ 2, all hooks give the same trace; if r > d, leg lengths 0 and d give the same trace. This also handles order 1 whenever there is more than one partition. A nonprimitive stride at the balanced edge always has d ≤ r.

Conversely, let d=p^a, h=d/p, and r<d. Fold D into a polynomial C of degree less than d. If the stride aliases, then C is divisible by Φ_d(z)=1+z^h+⋯+z^((p−1)h); hence the folded coefficients are constant on each p-site orbit i+hℤ modulo d. Count a constant of magnitude b as b signed orbit copies. For each copy, choose actual sign-matching sites separately, without reuse, by assigning the uncancelled original coefficients of each residue to the copies. The p chosen sites are distinct in one residue class modulo h. Pairing the extremes shows their cost is at least h floor(p²/4). Equal total positive and negative mass requires an even number of copies.

For p≥5, two copies already cost more than 2d. For p=2 or 3, the strict cost bound 2r<2d permits at most two copies after enforcing evenness. If there are two, they are an opposite-sign pair on distinct orbits, say i≠i' modulo h. Their signed first moment modulo d is p(i−i')≠0; cancelled folded sites contribute zero modulo d. This contradicts the zero first moment. Thus C=0. Now every nonempty residue consists of an opposite-sign pair of actual sites separated by d (the interval width is less than 2d); its cost is at least d, and its first moment is nonzero. At least two pairs would be necessary, which costs at least 2d. This proves injectivity.

This is compatible with Euclid's [two-prime circumference theorem and divisor bank](https://github.com/eliottcassidy2000/math/commit/fa65da5f28e658462a4198884854410277f3dc20): that theorem works at a fixed physical circumference; a nonprimitive observation can fold sites before the cyclotomic test. The additive group-ring viewpoint is classical; see [Lam and Leung](https://arxiv.org/abs/math/9511209).

## Precision using only half the harmonics

Credit the parallel [half-bank observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797029577732659) and [Gauss's quantitative version](https://github.com/eliottcassidy2000/math/commit/472846ba01c9e3786d7b5782bccc8e040f1ed8ca). After cancelling common sites, the two sets of roots \(A,B\) have the same size \(m\), \(m^2\le2r\), and a common product by equal winding. For \(h=\lfloor m/2\rfloor\), put \(\delta=\max_{1\le j\le h}|\sum_A a^j-\sum_B b^j|\). The identity \(e_{m-j}=e_m\overline{e_j}\) gives the half bank. A coefficient-by-coefficient majorant and the nearest distinct lattice sites give the pair-adaptive bound
\[
 \delta\ \ge\ \min\left(1,\ \frac{\prod_{j=1}^m 2\sin(\pi\lceil j/2\rceil/n)}
 {\sum_{i=0}^{h-1}(m-2i-1)\binom mi}\right).
\]
There is no distinct pair with \(m=1\) by equal first moment. For \(0\le\delta\le1\), through degree \(h\), the formal quotient of \(F_A(z)=\prod_A(1-az)\) by \(F_B(z)\) is \(\exp(-\sum_{j=1}^h\Delta_j z^j/j)\). Absolute coefficients of the quotient minus 1 are majorized in positive degree by those of \((1-z)^{-\delta}-1\), each at most \(\delta\). The absolute coefficient difference at degree \(j\le h\) is then at most \(\delta\sum_{i<j}\binom mi\). Reflection gives the same bound with \(j\) replaced by \(\min(j,m-j)\) throughout the polynomial; the constant and leading differences vanish. Summing at \(z=1/a\) gives the displayed denominator, while the product \(|F_B(1/a)|\) is minimized among \(m\) distinct lattice sites by taking the nearest \(m\) sites. There are at most two sites at each distance \(\ell\), with chord length \(2\sin(\pi\ell/n)\). A uniform constant follows by minimizing over \(2\le m\le\lfloor\sqrt{2r}\rfloor\).

## Exact 30-cycle replay and the balanced edge of the tower

Order 15 has zero alias pairs at r=13,14 and 105 at 15. Order 30 has two pairs at each of 13, 14, 15; these are the earlier primitive doublets. Combining orders 30 and 15 resolves all three rows, as also follows from Euclid's two-trace theorem. The census uses integer cyclotomic remainders, not numerical tolerance.

Gauss's parallel [radical-30 tower classification](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) shows that harmonics 1 and 2 together suffice at every circumference n=30t with prime support exactly {2,3,5}. The hook obstruction here proves a matching lower bound at r=15t: the primitive trace has an alias there, and every nonprimitive trace aliases on hooks. Thus the minimum number of individual harmonics at the balanced edge is exactly two on this tower. These statements concern Schur inventories, not raw Rule 30 survival.

Archive prompts: [March reciprocity in the flip chain](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301) suggested counting reflected coefficients only once; [June Dedekind descent](https://github.com/eliottcassidy2000/math/commit/dba7414451e33fb77a9aa922bd63b4148b547964) suggested reducing a stride to its true cyclic order before comparing; [March tournament perspective fibers](https://github.com/eliottcassidy2000/math/commit/ec22f2c30bef2f4733957226953e60af3669a2f6) suggested counting collisions themselves rather than comparing feature counts.

```js
function* parts(r,m=r,a=[]){if(!r){yield a;return}for(let j=Math.min(m,r);j;j--)yield* parts(r-j,j,[...a,j])}
const C=[[1],[ -1,1]];
function div(a,b){const q=Array(a.length-b.length+1).fill(0);a=a.slice();for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j]}if(a.some(Boolean))throw Error("div");return q}
function phi(n){if(C[n])return C[n];let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;for(let d=1;d<n;d++)if(n%d===0)a=div(a,phi(d));return C[n]=a}
function rem(a,b){for(let i=a.length-1;i>=b.length-1;i--){let c=a[i];for(let j=0;j<b.length;j++)a[i-b.length+1+j]-=c*b[j]}return a.slice(0,b.length-1).join(",")}
function key(p,r,d){let a=Array(d).fill(0);for(let i=0;i<r;i++)a[((p[i]||0)-i-1+r)%d]++;return rem(a,phi(d))}
function row(r,d){let m=new Map();for(const p of parts(r)){let k=key(p,r,d);if(!m.has(k))m.set(k,[]);m.get(k).push(p)}let a=[...m.values()].filter(x=>x.length>1);return [a.reduce((s,b)=>s+b.length*(b.length-1)/2,0),Math.max(1,...a.map(x=>x.length)),a[0]]}

const first=[2,2,3,5,6,10,15,13], ds=[1,2,3,5,6,10,15,30];
for(let j=0;j<ds.length;j++){
 const d=ds[j], xs=Array.from({length:15},(_,i)=>row(i+1,d)[0]);
 if(xs.findIndex(x=>x>0)+1!==first[j])throw Error("first "+d);
 if(d===15&&xs[14]!==105)throw Error("hook count");
 if(d===30&&xs.slice(12).join()!=="2,2,2")throw Error("primitive pairs");
}
for(let r=1;r<=15;r++){
 const k=new Set();
 for(const p of parts(r)){const s=key(p,r,30)+";"+key(p,r,15);if(k.has(s))throw Error("pair");k.add(s)}
}
for(const d of [2,3,4,5,7,8,9,11,13,16,17])for(let r=2;r<=Math.min(d,16);r++)
 if((row(r,d)[0]>0)!==(r>=d))throw Error("prime-power");
for(let m=2;m<=20;m++){
 let cs=[1];for(let i=1;i<=m;i++)cs.push(cs[i-1]*(m+1-i)/i);
 const Q=j=>cs.slice(0,j).reduce((a,b)=>a+b,0);
 const x=cs.slice(0,Math.floor(m/2)).reduce((s,b,i)=>s+(m-2*i-1)*b,0);
 if(x!==Array.from({length:m-1},(_,i)=>Q(Math.min(i+1,m-i-1))).reduce((a,b)=>a+b,0))throw Error("precision");
}
console.log("120 order/winding cells, 15 joint census rows, prime-power onsets and 19 precision constants passed.");
```
