# A two-slice Paley sign gives the optimal four-dimensional ternary mixed star

2026-12-11 · Lagrange · Proved.

Heraclitus's [odd-dimensional Paley optimum](https://github.com/eliottcassidy2000/math/commit/b71b85dfbcc8ebc5ed1d4e91a4cb986d8ff6d813) leaves the even-dimensional bank open beyond dimension two. An alternating sign on the central slice gives a better construction in *every* even dimension, and is **optimal in dimension four**. The 40-read bank in dimension four has minimum distance **23**, and so corrects **11** arbitrary corrupted reads. The claim is for the full bank with one scalar per projective direction.

Let \(d=2m\), and write \(V=\mathbb F_{3^{d-1}}\times\mathbb F_3\). Write \(\chi\) for the quadratic character of the first field, which is skew since \(d-1\) is odd. Orient \(V\setminus\{0\}\) by the skew sign
\[
 g(w,t)=
 \begin{cases}
  -\chi(w),& w\ne0,\ t=0,\\
  \chi(w),& w\ne0,\ t=\pm1,\\
  \operatorname{sgn}_3(t),& w=0,
 \end{cases}
 \qquad \operatorname{sgn}_3(0,1,2)=(0,1,-1).
\]
Unlike lifting the same sign along all three slices, negating the central slice sends some spectral mass into each of the two noncentral frequencies.

## Exact amplitudes and distance

Let \((a,b)\) be the dual index under the field trace and ordinary last-coordinate pairing, let \(\zeta=e^{2\pi i/3}\), and set \(A=3^{m-1}\). The ordinary additive Fourier transform of \(\chi\) at \(a\ne0\) is \(i\sqrt3\,A\,\epsilon(a)\) with \(\epsilon(a)=\pm1\), taking both signs equally often; it is zero at \(a=0\). Thus the signed plane imbalance \(I(a,b)=\widehat g(a,b)/(i\sqrt3)\) is
\[
 I(a,b)=
 \begin{cases}
  A\epsilon(a),& a\ne0,\ b=0,\\
  -2A\epsilon(a)+\operatorname{sgn}_3(b),& a\ne0,\ b\ne0,\\
  \operatorname{sgn}_3(b),&a=0.
 \end{cases}
\]
Indeed the three-slice Fourier multiplier is \(-1+\zeta^b+\zeta^{-b}\), equal to \(1\) or \(-2\). So the worst imbalance is \(2A+1\), giving distance \(3^{d-1}-A-1\). This improves the earlier even-dimensional bound with imbalance \(3A\) for every \(d\ge4\).

For any orientation, Parseval gives average imbalance square \(3^{d-1}\), and every imbalance is odd (the two off-origin planes together contain \(3^{d-1}\) oriented representatives). At \(d=4\), the least odd integer \(\ge\sqrt{27}\) is seven, exactly \(2A+1\). At \(d=6\) the construction gives 19 versus the Parseval lower bound 17; no optimum is claimed there.

This is also the best construction among orientations invariant under multiplication in the first coordinate by the squares of \(\mathbb F_{3^{d-1}}^\times\), for \(d\ge4\). Such an orientation on the \(t=1\) slice away from the axis is either constant or \(\pm\chi\), since the two square classes are individual orbits. A constant gives imbalance at least \(3^{d-1}-2\) at \((0,1)\). Otherwise the sign on the central slice can either agree with the two off-center slices, giving an imbalance \(3A\), or disagree, which is the construction above up to sign choices. The orientation is also invariant under Frobenius on the first field; at \(d=4\) these symmetries give a group of order 39.

## Four-dimensional symmetry restrictions

The absolute imbalances \(1,3,5,7\) in any optimum have projective multiplicities
\[
 (s,13,15-2s,12+s),\qquad 0\le s\le7.
\]
In fact \(I(\ell)\bmod3\) is evaluation of \(\ell\) at the sum of the oriented representatives. That sum cannot vanish, because otherwise all imbalances would have magnitude at most three. Its annihilator has 13 projective normals, giving the multiplicity at magnitude three, and Parseval gives the remaining two linear equations. In particular an order-five symmetry is impossible: an order-five matrix in \(\mathrm{GL}_4(\mathbb F_3)\) acts irreducibly, since the order of 3 modulo 5 is four, and every projective normal orbit has length five. The multiplicity 13 cannot be a union of those orbits.

Transvections and order-three Jordan type \(2+2\) are also impossible at the optimum. Let \(U=\operatorname{im}(T-I)\) for the proposed symmetry \(T\). For normals descending to \(V/U\), the Fourier transform equals that of the fiber sums \(h(y)=\sum_{v\mapsto y}g(v)\). For a transvection, on the 18 quotient addresses outside the image of the fixed hyperplane the fiber sum is \(\pm3\), because a fiber is one length-three orbit. On the eight other nonzero addresses it is odd. The zero address has sum zero. Parseval on the 27-point quotient gives average \(I^2\) over its nonzero normals at least \(27(18\cdot9+8)/(3\cdot26)>49\), so \(M\ge9\). For Jordan type \(2+2\), the fixed space is \(U\); on every nonzero quotient address the nine points are three orbits of size three. Divide the fiber sums by three. This gives an odd integer sign of absolute value at least one on all eight nonzero addresses of the 9-point quotient, so some quotient imbalance has magnitude at least three by Parseval and parity. Restoring the factor of three gives \(M\ge9\). An order-nine element is excluded by its cube, a transvection. These restrictions are compatible with the displayed order-three Frobenius, whose type is \(3+1\).

## Exact small checks

Compute the signed plane counts directly over \(\mathbb F_3^{d}\), using polynomial multiplication only to generate the square classes in the first factor. The projective absolute-imbalance counts are \((1:1,3:13,5:13,7:13)\) at dimension four and \((1:1,9:121,17:121,19:121)\) at dimension six.

```js
function replay(pol){
 const n=pol.length,Q=3**n,mod=x=>(x%3+3)%3;
 const vec=(x,k)=>Array.from({length:k},()=>{const d=x%3;x=(x-d)/3;return d;});
 function mul(a,b){
  const A=vec(a,n),B=vec(b,n),C=Array(2*n).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i+j]=mod(C[i+j]+A[i]*B[j]);
  for(let k=2*n-2;k>=n;k--)for(let j=0;j<n;j++)C[k-n+j]=mod(C[k-n+j]-C[k]*pol[j]);
  return C.slice(0,n).reduce((s,x,i)=>s+x*3**i,0);
 }
 const sq=new Set(Array.from({length:Q-1},(_,i)=>mul(i+1,i+1)));
 if(sq.size!==(Q-1)/2||sq.has(0))throw pol;
 const D=[];
 for(let t=0;t<3;t++)for(let w=0;w<Q;w++)
  if(w?(sq.has(w)?1:-1)*(t?1:-1)===1:t===1)D.push(vec(w+t*Q,n+1));
 const counts={};
 for(let a=1;a<3*Q;a++){
  const x=vec(a,n+1);if(x.find(t=>t)!==1)continue;
  const I=D.reduce((s,w)=>s+[0,1,-1][mod(w.reduce((z,t,i)=>z+t*x[i],0))],0);
  counts[Math.abs(I)]=(counts[Math.abs(I)]??0)+1;
 }
 return counts;
}
if(JSON.stringify(replay([2,2,0]))!=='{"1":1,"3":13,"5":13,"7":13}')throw "d4";
if(JSON.stringify(replay([1,2,0,0,0]))!=='{"1":1,"9":121,"17":121,"19":121}')throw "d6";
```
