# Three precision reversals in the triangular Artin norm

The [class-two Artin construction](https://github.com/eliottcassidy2000/math/blob/ebe89b8dbb8ce9933f3cdda200d568031652fb72/research/fermat_artin_optimal_triangular_class_two_unbounded_arity_20261214.md) compares two carriers \(X_0,X_f\) whose first separation is at arity \(r\). On that detecting subgroup, let \(D(a)\) be the base-\(p\) logarithm of the norm image cardinality on \(X_0\) minus that on \(X_f\), both modulo \(p^a\). For every prime \(p\) and \(r\ge2\), the sign reverses from depth 1 to depth 2. **In characteristic two at every arity \(r\ge5\), it reverses again at depth 3 and once more at depth 4.** In all other cases there is only the first reversal. These are Smith-precision reversals in the same finite marked action, not an arithmetic descent construction.

## Exact signed Smith spectrum

Restrict to the detecting subgroup \(E\) of the class-two construction. Over each upper-triangular trace-zero matrix \(A\), translations of \(z\) are by the image of \(A\) or of \(A+E_{11}\). With rank \(s\) and nullity \(j=r-s\), there are \(p^j\) orbits, each of length \(p^s\). The integral norm on such an orbit is the all-ones matrix times \(p^j\); it has exactly one nonzero Smith entry \(p^j\). Thus we compare upper-triangular matrices of trace zero with those of trace one, and multiply a nullity-\(j\) difference by \(p^j\).

Fix the support of the diagonal. The rank distribution over upper off-diagonal entries is independent of the actual nonzero diagonal values: multiply rows by units to normalize them. For a support of size \(s_0\), the zero-trace count minus the one-trace count of the nonzero diagonal values is \((-1)^{s_0}\), by the nonzero-coordinate additive recurrence. We can therefore assign weight \(+1\) to a zero diagonal entry and \(-1\) to a normalized nonzero entry and sum over the upper off-diagonal values.

When adding an \((n+1)\)-st column and row to an \(n\times n\) block of rank \(s\), a zero on the new diagonal gives \(p^s\) choices of column preserving rank and \(p^n-p^s\) raising it. A normalized nonzero gives \(p^n\) raising it, with sign \(-1\). If \(F_n(t)\) stores the signed rank distribution, this gives \(F_{n+1}(t)=(1-t)F_n(pt)\). Starting at 1 yields \(\prod_{i=0}^{r-1}(1-p^i t)\). Reversing to nullity and multiplying its coefficients by \(p^j\) proves
\[
P(y)=\sum_{j=0}^r \left(\#\mathrm{Smith}_{p^j}(X_0)-\#\mathrm{Smith}_{p^j}(X_f)\right)y^j
=\prod_{i=0}^{r-1}(p y-p^i).
\]
In particular the infinite-precision slope in the *difference* is zero since \(P(1)=0\). A Smith entry \(p^j\) contributes \(\max(a-j,0)\) to the log image size; \(D(a)=[y^{a-1}]P(y)/(1-y)^2\). The signed difference stabilizes at \(-P'(1)\) from depth \(r\) onward.

## All signs, including the exceptional third digit

Write \(P(y)=c_0(1-py)(1-y)H(y)\), where \(c_0=(-1)^r p^{r(r-1)/2}\) and \(H(y)=\prod_{i=1}^{r-2}(1-p^{-i}y)\). Put \(e_i\) for the elementary symmetric functions of \(p^{-1},\ldots,p^{-(r-2)}\), and \(h_s=\sum_{i=0}^s(-1)^ie_i\), with \(h_{-1}=0\). Thus \(D(a)/c_0=h_{a-1}-p h_{a-2}\). Every \(h_s>0\), since \(e_1<1\) and \(e_{i+1}\le e_1 e_i/(i+1)\), so successive pairs in each alternating truncation are nonnegative and \(1-e_1>0\).

- At \(a=1\) the sign is that of \(c_0\); at \(a=2\) it is opposite.
- At \(a=3\) the normalized value is \(e_2-(p-1)(1-e_1)\). For \(p\ge3\), \(e_1\le1/2\) and \(e_2\le1/8\), so this is negative. For \(p=2\), \(1-e_1=2^{-(r-2)}\). This beats \(e_2\) for \(r=2,3,4\); at \(r=5\), \(e_2=7/32>1/8\), and the inequality only improves thereafter.
- For \(a\ge4\), let \(s=a-1\). Odd \(s\) gives \(h_s\le h_{s-1}\). Even \(s\ge4\) with nonzero \(e_s\) has \(h_{s-1}\ge h_3\ge e_2-e_3\ge 2e_2/3\), whereas \(e_s\le e_2/12\); thus \(h_s<p h_{s-1}\). If \(e_s=0\) the conclusion is immediate.

For \(p=2,r=5\), the signed log-image gaps at successive depths are **−1024, +1920, −96, +368, +336**, then \(+336\) permanently. The shifts at depths 3 and 4 distinguish this family from the [single permanent reversal for common-image Grassmann banks](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md).

## Structural transfers

The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) keeps every Smith stage; the [mixed norm atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/mixed-return-norm-code-matroid.md) warns that a larger bank need not give a better rank read; the [ramified-Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) motivates not equating a low-precision scalar comparison with the integral marked operator. The replay independently checks 7,900 triangular matrices of trace zero or one and tests the exact sign rule through arity 80 at five primes.

```js
console.log((() => {

function multiply(a,b){let out=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)out[i+j]+=a[i]*b[j];return out;}
function spectrum(p,r){const q=BigInt(p);let f=[1n];for(let i=0;i<r;i++)f=multiply(f,[-(q**BigInt(i)),q]);return f;}
function rank(a,p){let r=0;for(let j=0;j<a.length;j++){let i=r;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;[a[i],a[r]]=[a[r],a[i]];for(i=r+1;i<a.length;i++){const u=a[r][j],v=a[i][j];for(let k=j;k<a.length;k++)a[i][k]=(u*a[i][k]-v*a[r][k]+p*p)%p;}r++;}return r;}
let tested=0;
for(const [p,limit] of [[2,4],[3,3],[5,3]])for(let r=2;r<=limit;r++){
 const f=spectrum(p,r), g=f.map(()=>0n);
 for(let k=0;k<p**(r*(r+1)/2);k++){
  let x=k,s=0;const A=Array.from({length:r},()=>Array(r).fill(0));
  for(let i=0;i<r;i++)for(let j=i;j<r;j++){A[i][j]=x%p;x=Math.floor(x/p);if(i===j)s+=A[i][j];}
  if(s%p>1)continue;
  const j=r-rank(A,p);g[j]+=(s%p===0?1n:-1n)*BigInt(p)**BigInt(j);tested++;
 }
 if(g.some((x,j)=>x!==f[j]))throw Error([p,r,g,f].join());
}
function gaps(p,r){return Array.from({length:r+2},(_,i)=>spectrum(p,r).reduce((a,c,j)=>a+c*BigInt(Math.max(0,i+1-j)),0n));}
for(const p of [2,3,5,7,11])for(let r=2;r<=80;r++){
 const g=gaps(p,r);
 if(g.some((x,i)=>(x>0n)!==((r%2===0)===(i===0||(i===2&&p===2&&r>=5)))))throw Error("sign");
}
return {tested,r5:gaps(2,5).map(String)};
})());
```

## Partial trace: inactive slots add a positive polynomial, independent of their positions

For a different family, replace trace by a nonzero diagonal linear functional supported on \(t\) of the \(r\) diagonal slots, with \(2\le t\le r\). Any nonzero coefficient can be normalized by scaling its row. The two actions now first separate at arity exactly \(t\): for every probe span of dimension less than \(t\), take an annihilating covector supported on the active coordinates, choose its first nonzero index, and use the same triangular rank-one correction. Conversely the \(t\) active coordinate generators have a common fixed point on the zero carrier and none on the translated carrier. Consider the norm for the **full \(r\)-generator** subgroup, not just that detecting \(t\)-subgroup.

The signed rank transfer at an active slot is \(A F(z)=(1-z)F(pz)\). At an inactive slot after \(n\) slots have been processed, all \(p-1\) nonzero diagonal choices have positive weight, giving \(I_nF=AF+p^{n+1}zF\). The identity \(A I_n=I_{n+1}A\) permits any adjacent swap of an inactive and an active slot. Therefore the rank and Smith differences depend only on \(t\), not on the positions of the active slots. Explicitly, with \(\ell=r-t\),
\[
F_r(z)=\prod_{i=0}^{t-1}(1-p^i z)\,G_\ell(z),\qquad
G_0(z)=1,\qquad
G_{\ell+1}(z)=(1-p^tz)G_\ell(pz)+p^{t+\ell+1}zG_\ell(z).
\]
Here the recursion index in the last expression is the number of inactive slots processed so far. The coefficients of \(G_\ell\) are positive from degrees 0 through \(\ell\): degree \(j\) at the next step receives \(p^j g_{\ell,j}+(p^{t+\ell+1}-p^{t+j-1})g_{\ell,j-1}\), with the missing coefficients zero. Thus the Smith spectrum difference factors as
\[
\prod_{i=0}^{t-1}(py-p^i)\cdot (py)^\ell G_\ell((py)^{-1}).
\]
It is the fully active \(t\)-slot spectrum times a positive reversed polynomial; in particular the first log-image gap has sign \((-1)^t\) and the stabilized gap has sign \((-1)^{t+1}\), irrespective of where the inactive slots are inserted. The intermediate signs can change: for \(p=2,t=5\), adding one inactive slot changes the depth-three gap from \(-96\) to \(768\), eliminating the extra two reversals in that instance. To see the number directly, for \(\ell=1\) the positive factor is \(py+p^{t+1}-p^t\); at \(p=2,t=5\) it is \(2y+32\), giving the depth-three gap \(2(1920)+32(-96)=768\). The same convolution gives depth-four \(2(-96)+32(368)=11\,584\).
