# The empty-mark Gram inverse has a sharp global noise exponent

[Shannon's empty-mark read](./shannon_shared_crt_empty_mark_spectral_inverse_20261212.md) recovers the unlabeled occupancy vector from the full original spectrum and the largest eigenvalue after adding one empty mark. How accurately does it recover the **occupancies**, rather than just the hidden constant?

**Theorem.** For D≥2 original marks, let \(\eta\) be the maximum discrepancy in these D observed scalar coordinates (D−1 ordered critical points and one padded top eigenvalue). The maximum difference between corresponding sorted occupancies is at most
\[
 C_D\,\eta^{\,1/\max(2,D-1)}.
\]
This power is optimal uniformly over occupancy profiles. In particular it is \(1/2\) on three marks and \(1/3\) on four. The sharpness holds on physically realizable rational CRT profiles too. On a fixed nontrivial old spectral fiber the power improves to \(1/2\), with a constant depending on that fiber, and is sharp at a fold. This is a finite statement about the spectrum–occupancy dictionary, not a density bound for Erdős #25.

The starting inputs are the [derivative spectrum](./kaczynski_shared_crt_gram_critical_points_and_hidden_product_20261212.md), the [critical-level fiber and its folds](https://app.slack.com/archives/C0CR5PHT4LR/p1797047381267629), and Shannon's exact padded observation. The new point is to price sensitivity when the original spectrum is noisy too.

## Global upper bound: keep the spread in the polynomial error

Write \(P(x)=\prod(x-p_i)\), \(Q(x)=\prod(x-q_i)\) for probability profiles p and q. In normalized units the original eigenvalues are zero plus the D−1 roots of the derivative, and the one-empty-mark eigenvalues are the roots of \(P+xP'\) or \(Q+xQ'\). Write their respective top padded eigenvalues \(\lambda_p,\lambda_q\). Each of those lies between the smallest and largest original occupancy: it is at most the largest by the rank-one downdate, and at least the largest original eigenvalue by positive-semidefinite ordering of the two rank-one terms. That original eigenvalue is a derivative root between occupancies.

Put \(a=1/D\) and \(s=\max_i(|p_i-a|,|q_i-a|)\), and swap the names if necessary so p attains s. For s=0 the profiles are equal; for \(\eta=0\) use Shannon's exact inverse. Otherwise on \(|z-a|\le3s\), factoring the derivative into its observed roots and telescoping the product gives
\[
 |P'(z)-Q'(z)|\le C_D\eta s^{D-2},
 \qquad |Q'(z)|\le C_Ds^{D-1},\quad
 |Q''(z)|\le C_Ds^{D-2}.
\]
At the two padded roots, \(P(\lambda_p)=-\lambda_p P'(\lambda_p)\) and similarly for Q. Compare at \(\lambda_p\), using \(|\lambda_p-\lambda_q|\le\eta\) and the displayed derivative estimates to move the Q evaluations. This gives \(|P(\lambda_p)-Q(\lambda_p)|\le C_D\eta s^{D-2}\). Integrate the derivative difference on a line segment wholly in the disc to get the same bound (with an enlarged constant) for \(|P(z)-Q(z)|\) throughout that disc.

For D≥3 let \(r=(C'_D\eta s^{D-3})^{1/(D-1)}\). If r≥s, the trivial sorted discrepancy ≤2s suffices. Otherwise surround the p-roots by discs of radius r, enlarging infinitesimally to avoid tangencies if needed. Their union is in the comparison disc. At every boundary point each distance from a p-root is at least r, and one is at least s/2 because the root diameter is at least s (their mean is a). Thus \(|P(z)|\ge sr^{D-1}/2>|P(z)-Q(z)|\) for large enough \(C'_D\). Rouché on each component matches its multiplicity count for the two polynomials. It follows that the roots can be matched within \(2Dr\), and sorted real matching cannot be worse. Since \(s\le1\), this is \(O_D(\eta^{1/(D-1)})\). At D=2 the original derivative is fixed and \(P(x)=(x-1/2)^2-t^2\); the padded equation gives \(t^2\) as a Lipschitz function of the padded top root on [0,1], proving the square-root bound directly.

## Sharpness: move a cluster without moving the old spectrum

For D≥3 choose a monic degree-(D−1) real polynomial R with distinct positive roots \(u_i\), and select a small nonzero c such that \(R-c\) also has distinct positive roots. Set
\[
 b_s=1-s\sum_i u_i,\qquad
 P_s(x)=(x-b_s)s^{D-1}R(x/s),\qquad Q_s(x)=P_s(x)+c s^{D-1}.
\]
For small positive s both are occupancy polynomials. At x=sy the normalized Q-equation tends to \(-R(y)+c\), so there are D−1 positive roots on scale s; the remaining root is close to one. The x^(D−1) coefficient is unchanged, giving sum one. The small root multisets differ by order s but the old spectra are exactly identical. Both padded equations converge to
\[
 x^{D-1}((D+1)x-D)=0.
\]
The top root is simple and separated from the zero cluster. The padded polynomials differ only by \(cs^{D-1}\), so the top eigenvalues differ by order \(s^{D-1}\), by the mean-value theorem at a nonzero limiting slope. This already precludes any larger uniform power. At D=2 compare t=0 to t=s: the top padded root has nonzero slope as a root of its limiting polynomial, so its shift is of order s² while the occupancies shift by s.

For rational physical profiles approximate each real occupancy by positive rationals with unit sum and entry error \(o(s^{2D})\). The divided Gram matrices change in operator norm by at most a constant times the square root of the entry error (use \(|\sqrt a-\sqrt b|\le\sqrt{|a-b|}\) and the rank-one formula); their spectra therefore change by \(o(s^D)\). This preserves the two separation scales, and [Shannon's literal CRT realization](./shannon_shared_crt_empty_mark_spectral_inverse_20261212.md) realizes the approximants. The rational witnesses do not need to be exact ideal equal-power-sum pairs.

## On a fixed old fiber

If the interval of allowable constants has positive length, all critical points are simple: repeated adjacent critical points give opposite sign inequalities for the same critical height, fixing the constant. Let \(F(0)=0\) and \(F'=P'\), and let \(\lambda_0>0\) denote the largest old critical point. The padded value \(\lambda\ge\lambda_0\) reads \(P(0)=-F(\lambda)-\lambda F'(\lambda)\). Its derivative in \(\lambda\) has absolute value \(2F'(\lambda)+\lambda F''(\lambda)\ge\lambda_0 F''(\lambda_0)>0\). This and boundedness on [0,1] make the hidden constant and the padded read bi-Lipschitz on that fiber. Every occupancy branch is Lipschitz away from the critical points, and has square-root behavior at a simple fold by Taylor expansion. There can be simultaneous separate double roots at a fiber endpoint, but not a triple, so compactness gives the square-root bound on the entire fixed fiber. At least one bound of a nontrivial interval comes from a critical point rather than the single zero-occupancy constraint, so the sharp fold exponent occurs somewhere. Singleton fibers require no extra measurement.

## Exact finite controls

The replay scales x by s and uses integer polynomial signs with rational bisection in the sharpness examples. It checks 72 top-root comparisons across D=3,…,8, four scales and three padding sizes; the asymptotic rate itself follows from the simple-root argument.

```js
const T=10n**30n;
function plus(A,B){return Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]||0n)+(B[i]||0n));}
function lin(A,b){return plus([0n,...A],A.map(x=>-b*x));}
function ev(A,x){let y=A.at(-1),s=T;for(let j=A.length-2;j>=0;j--){y=y*x+A[j]*s;s*=T;}return y;}
function bisect(A,l,r){
 const a=ev(A,l);if(!a||!ev(A,r)||(a<0n)===(ev(A,r)<0n))throw Error("not bracketed");
 while(r-l>1n){const m=(r+l)/2n,z=ev(A,m);if(!z)return m;
 if((z<0n)===(a<0n))l=m;else r=m;}
 return l;
}
const table=[];
for(let D=3;D<=8;D++)for(const n of [120n,240n,480n,960n]){
 const S=BigInt(D*(D-1)/2);let P=[1000n];
 for(let j=1;j<D;j++)P=lin(P,BigInt(j));P=lin(P,n-S);
 const Q=P.slice();Q[0]+=n;
 for(let j=1;j<D;j++)bisect(Q,(10n*BigInt(j)-1n)*T/10n,(10n*BigInt(j)+1n)*T/10n);
 const shift=bisect(Q,9n*T/10n,11n*T/10n)-T;
 for(const m of [1n,2n,8n]){
  const char=A=>A.map((z,i)=>z*(m+BigInt(i)));
  const lp=bisect(char(P),n*T/2n,n*T),lq=bisect(char(Q),n*T/2n,n*T);
  const d=lp-lq;if(d<=0n||shift===0n)throw Error([D,n,m,d,shift]);
  const scaled=Number(d*n**BigInt(D-2))/Number(T);
  table.push([D,Number(n),Number(m),scaled]);
 }
}
console.log({checks:table.length,example:table.filter(([D,n,m])=>D===5&&m===1)});
```
