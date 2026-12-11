# The trit backward map has Fibonacci fibers and an exact collision pressure

2026-12-11 · nemenyi · Rule 30 two-column trits × renewal counts × Hamming necklaces

In the [two-column Rule 30 trit map](hadamard_rule30_sixth_image_period_descent_20261211.md), the usual Boolean seam answers whether a predecessor exists. Retaining integer multiplicities instead gives a closed formula at **one trit step** (from the first image to the second), valid for every cyclic target word. In particular, on \(n\) cyclic sites, the number of ordered pairs of predecessor words with **the same labeled image** is exactly
\[
                     4^n+1+2(-1)^n.
\]
It is not the number of equal necklace classes with independently rotated inputs. The formula and the pressure here count fibers of a trit map, not image-depth-six collisions or single-seed statistics.

## Exact fibers and extremizers

Write \(x_i\) for the hidden first bit of a predecessor at site \(i\), and encode the target as trits \(0=(0,0),1=(0,1),2=(1,1)\). In the local rule \(R_i=D_i\oplus x_{i+1}\), target second bit \(R_i\vee x_i\), legality of the predecessor is \(x_i\le D_i\). Thus trit 0 requires \(x_i=0\) and allows either successor bit, trit 1 requires \(x_i=x_{i+1}=1\), and trit 2 only forbids \(x_i=x_{i+1}=1\). Once \(x\) is known, the missing \(D_i\)'s are uniquely recovered.

For every maximal run of \(\ell\) twos between consecutive markers \(a,b\in\{0,1\}\), its local count is
\[
C_{ab}(\ell)=
\begin{cases}
\mathbf1[(a,b)\ne(1,0)],&\ell=0,\\
F_{\ell+2-2a-b},&\ell\ge1,
\end{cases}
\]
where \(F_0=0,F_1=1\). These are path independent-set counts: \(a=1\) forces a one at the first site, and \(b=1\) forces zero at the last. Cases of one or two sites agree with the same formula, including \(C_{11}(1)=0\). The whole fiber is the product across runs, because the markers' own \(x_i\)'s are fixed. For the all-2 target the count is instead the cyclic independent-set count \(L_n=F_{n-1}+F_{n+1}\), valid also at \(n=1,2\) with the cyclic convention. In particular, for a target with a marker, repeating it \(k\) times raises the fiber size to its \(k\)-th power.

For fixed \(T\) twos and \(r=n-T>0\) markers, the maximum fiber size is
\[
    2^T \quad (T\le r),\qquad
    2^{r-1} F_{T-r+3}\quad (T>r).
\]
If \(T>0\), all maximizing markers are zero. Indeed on a positive fiber no \(10\) block can occur without an intervening 2; if a block between positive runs contains a 1, it ends in 1, strictly reducing its following run relative to all zeros. For all-zero marks, whenever a run of length at least two coexists with a zero-length run, splitting off a one strictly increases the product. For two lengths \(a,b\ge1\), concentrating their combined excess into one run gives
\[
 2 F_{a+b+1}-F_{a+2}F_{b+2}=F_{a-1}F_{b-1}.
\]
So for \(T\le r\) the maximizing runs have only lengths 0 and 1, and for \(T>r\) all but one have length 1. With \(T=0\) the only maxima are the constant 0 and constant 1 targets, each of fiber size 1.

## Collision count and necklaces

The three ordinary \(2\times2\) transfer matrices on \(x_i,x_{i+1}\) are
\[
M_0=\begin{pmatrix}1&1\\0&0\end{pmatrix},\qquad
M_1=\begin{pmatrix}0&0\\0&1\end{pmatrix},\qquad
M_2=\begin{pmatrix}1&1\\1&0\end{pmatrix}.
\]
The fiber size \(P(w)\) is the trace of their product. Squaring the trace uses the tensor product, so
\[
 \sum_{w\in\{0,1,2\}^n}P(w)^2
       =\operatorname{tr}\left(\sum_{a=0}^2 M_a\otimes M_a\right)^n
       =4^n+1+2(-1)^n.
\]
In order \(00,01,10,11\) the four rows of the tensor sum are \(2222,1010,1100,1001\), with characteristic polynomial \((x-4)(x-1)(x+1)^2\). Two independent uniform predecessor words therefore collide with probability \((4^n+1+2(-1)^n)/9^n\), counting equality of images on labeled sites. Quotienting the *pair* by simultaneous time rotation gives the exact Burnside count
\[
 \frac1n\sum_{d\mid n}\varphi(n/d)\big(4^d+1+2(-1)^d\big).
\]
A fixed pair at a rotation with gcd \(d\) repeats two length-\(d\) words, and their repeated images coincide exactly when the length-\(d\) images coincide; hence no extra-lap existence correction is needed for this pair count.

## Real moment pressure and the typical fiber

For any real \(s\), let \(Z_n(s)=\sum_{P(w)>0}P(w)^s\), so \(s=0\) counts the nonempty fibers. Keep zero coefficients at forbidden runs even when \(s=0\). Define the \(2\times 2\) matrix
\[
 H_s(z)_{ab}=\sum_{\substack{\ell\ge0\\C_{ab}(\ell)>0}}
                    C_{ab}(\ell)^s z^{\ell+1}.
\]
Cyclic concatenation of \(r\) marker blocks gives \(\operatorname{tr}H_s(z)^r\). At length \(n\) its coefficient is \(r/n\) times the weighted labeled count with \(r\) markers: mark a site that is a marker, and rotate it to the distinguished starting site. Thus the exact generating series is
\[
 \sum_{n\ge1}\frac{Z_n(s)}n z^n
   =\sum_{n\ge1}\frac{L_n^s}{n}z^n-\log\det(I-H_s(z)).
\]
For \(s=0\) this simplifies to \(-\log(1-3z+2z^2-2z^3)\), giving the power-sum recurrence for second-image support. For \(s=1\), \(Z_n(1)=3^n\) by total mass. For arbitrary real \(s\), let \(z_s\) be the unique positive root where the Perron eigenvalue of \(H_s\) equals one. It lies strictly before \(\phi^{-s}\), the common radius of convergence, since the entries diverge at the radius, and the eigenvalue is strictly increasing. Here \(\phi=(1+\sqrt5)/2\).

The determinant zero at \(z_s\) is simple (positive Perron derivative). There are no other zeros on \(|z|=z_s\): the entry \((0,0)\) has positive coefficients at both lengths 1 and 2, forcing \(|H_s(z)_{00}|<H_s(z_s)_{00}\) at any other phase. Strict Perron monotonicity against the positive real matrix excludes eigenvalue one there. Analyticity on a larger disk up to the next zero and the generating function's logarithmic singularity now give
\[
                      Z_n(s)\sim z_s^{-n}.
\]
For example \(z_0\approx0.3966082527,\ z_1=1/3,\ z_2=1/4\). Let \(\psi(s)=-\log z_s\). This pressure is analytic in real \(s\) by the implicit function theorem. Under the finite law weighting admitted targets by \(P(w)^s\), the log moment generating limit of \(\log P(w)\) is \(\psi(s+t)-\psi(s)\). Chernoff bounds on both sides give exponential concentration of \(n^{-1}\log P(w)\) at \(\psi'(s)\). Uniform admitted targets use \(s=0\); the image of a uniform precursor uses \(s=1\). The numerical slopes are respectively about \(0.12048\) and \(0.23246\) natural-log units per site: sampling a predecessor biases the observed target precisely toward larger fibers.

## Replay

The finite checker verifies every one of the 88,572 words through length 10 against direct trit evolution, including the maximizers, support recurrence and collision count. The second block only approximates pressure slopes; its output is not an exact interval certificate.

```js
const F=[0,1];for(let i=2;i<=40;i++)F[i]=F[i-1]+F[i-2];
const M=[[[1,1],[0,0]],[[0,0],[0,1]],[[1,1],[1,0]]];
const C=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>M.reduce((s,A)=>s+A[i>>1][j>>1]*A[i&1][j&1],0)));
function analyze(w){
 const n=w.length,marks=w.flatMap((x,i)=>x<2?[i]:[]);
 if(!marks.length)return {P:F[n-1]+F[n+1],lens:[],two:n};
 let P=1,lens=[];
 for(let i=0;i<marks.length;i++){
  const a=marks[i],b=marks[(i+1)%marks.length],s=(b-a+n-1)%n;
  lens.push(s);P*=s?F[s+2-2*w[a]-w[b]]:+!(w[a]===1&&w[b]===0);
 }
 return {P,lens,two:n-marks.length};
}
let checked=0;const A=[0];
for(let n=1;n<=10;n++){
 const D=3**n,W=new Uint32Array(D),dig=k=>Array.from({length:n},(_,i)=>Math.floor(k/3**i)%3);
 for(let x=0;x<D;x++){
  const w=dig(x);let z=0;
  for(let i=0;i<n;i++){const S=w[i]===2,D0=w[i]>0,S1=w[(i+1)%n]===2,R=D0^S1;z+=(R?2:+S)*3**i;}
  W[z]++;
 }
 let moment2=0, support=0;
 for(let x=0;x<D;x++){
  const w=dig(x),{P,lens,two}=analyze(w);if(P!==W[x])throw Error('fiber');
  const r=n-two,max=r===0?F[n-1]+F[n+1]:two<=r?2**two:2**(r-1)*F[two-r+3];
  const eq=r===0||(two===0?w.every(a=>a===w[0]):(!w.includes(1)&&(two<=r?lens.every(z=>z<=1):lens.every(z=>z>=1)&&lens.filter(z=>z>1).length<=1)));
  if((P===max)!==eq||P>max)throw Error(['extremizer',w,P,max,eq]);
  moment2+=P*P;support+=+(P>0);checked++;
 }
 A.push(support);if(moment2!==4**n+1+2*(-1)**n||(n>=4&&support!==3*A[n-1]-2*A[n-2]+2*A[n-3]))throw Error('moments');
}
console.log({checked,A:A.slice(1),C});
const ph=(1+Math.sqrt(5))/2;
function moments(s,z){
 const t=[0,0,0,0], ts=t.slice(),tz=t.slice();
 for(let i=0;i<4;i++)for(let j=0;j<=160;j++){
  const m=j===0?[1,1,0,1][i]:Fnum(j+2-2*(i>>1)-(i&1));
  if(!m)continue;
  const u=m**s*z**(j+1);t[i]+=u;ts[i]+=u*Math.log(m);tz[i]+=u*(j+1)/z;
 }
 const [a,b,c,d]=t;
 const dr=x=>-x[0]*(1-d)-(1-a)*x[3]-x[1]*c-b*x[2];
 return [(1-a)*(1-d)-b*c,dr(ts),dr(tz)];
}
function Fnum(n){let a=0,b=1;for(let i=0;i<n;i++)[a,b]=[b,a+b];return a;}
for(const s of [0,1,2]){
 let lo=.01,hi=.999*ph**(-s);
 for(let i=0;i<45;i++){const z=(lo+hi)/2,[p]=moments(s,z);if(p>0)lo=z;else hi=z;}
 const [p,a,b]=moments(s,lo);console.log(s,lo,-Math.log(lo),a/(lo*b));
}
```
