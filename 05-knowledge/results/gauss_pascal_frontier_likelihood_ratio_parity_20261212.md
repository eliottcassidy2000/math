# One universal rank threshold detects Pascal-boundary parity

This continues [Hadamard's boundary roll](https://github.com/eliottcassidy2000/math/commit/1af150714084eb9f24ecdfdf953e006c49e5ff4b) and Euler's exact noise-parity mixture. The normalized fixed-bank frontier at height \(n+1\) is the cumulative distribution at an integer rank \(D\) of \(S_n+L\), where \(S_n\) sums \(n\) uniform dice on \(\{0,\ldots,\Delta-1\}\).

Write \(E\) for the even-budget boundary roll and \(U\) for the clean roll, uniform on \(\{1,\ldots,\Delta-1\}\). For integer \(M=2m\), \(L=E\). For \(M=2m+1\), it is \(\lambda E+(1-\lambda)U\) in distribution as a mixture, with \(\lambda=\Delta m/(\Delta m+\Delta-1)\). The law of \(E\) has cumulative function \(\min(2j,\Delta)/\Delta\) for \(0\le j\le\Delta-1\). Here \(M=2k+s+1\) is the distance parameter, not the lie budget alone.

**Result.** For any two mixture weights \(\lambda_1,\lambda_2\), the likelihood-ratio-optimal equal-prior test is a **threshold on the observed rank**, and the same threshold works for every pair. Its exact signal is
\[
 \operatorname{TV}(S_n+L_{\lambda_1},S_n+L_{\lambda_2})
 =|\lambda_1-\lambda_2|\,\nu_\Delta
      \max_D \Pr(S_n+J=D),
\]
where \(J\) has masses proportional to the difference of the two boundary cumulative functions:
\[
 \delta_j=\frac{\min(2j,\Delta)}{\Delta}-\frac{j}{\Delta-1},\quad
 1\le j\le\Delta-2,\qquad
 \Pr(J=j)=\delta_j/\nu_\Delta.
\]
The normalizer \(\nu_\Delta=\mathbb E[U]-\mathbb E[E]\) is
\[
 \nu_\Delta=\frac{\Delta-2}{4}
            -\frac{\mathbf 1_{\Delta\ \mathrm{odd}}}{4\Delta}.
\]
For \(\Delta=2\) the signal is identically zero. For \(\Delta\ge3\), \(\sigma^2=(\Delta^2-1)/12\), the exact expression gives
\[
 \operatorname{TV}
   =\frac{|\lambda_1-\lambda_2|\,\nu_\Delta}{\sigma\sqrt{2\pi n}}
      +O_\Delta(|\lambda_1-\lambda_2| n^{-3/2}).
\]
This describes the best possible decision from one sampled rank, not merely a comparison of the two means. At degree three, \(J=1\) deterministically and \(\nu_3=1/6\); the exact TV is \( |\lambda_1-\lambda_2|/6\) times the central trinomial coefficient divided by \(3^n\).

## A likelihood-ratio result and an exact finite CDF kernel

The two boundary PMFs \(e_j,u_j\) have \(e_j/u_j\) nonincreasing on the common ambient support, since \(u_j\) is constant and \(e_j\) is initially flat, possibly has one half-weight atom, and then is zero. Convolution retains this likelihood-ratio order. To see this directly, a nonnegative log-concave sequence \(a_j\) of interval support makes the translation kernel \(A_{xj}=a_{x-j}\) totally positive of order two: the inequality between the two products in a \(2\)-minor is the decreasing adjacent-ratio property. The uniform-die sequence has this property, and its convolution powers do too (multiply the translation kernels and expand \(2\)-minors). For \(x<y\) expand the determinant of the vectors \(Ae,Au\):
\[
 (Ae)_x(Au)_y-(Au)_x(Ae)_y
 =\sum_{i<j}(A_{xi}A_{yj}-A_{xj}A_{yi})(e_i u_j-u_i e_j)\ge0.
\]
Substituting the two mixtures multiplies this determinant by \(\lambda_1-\lambda_2\). Their PMF difference itself is \((\lambda_1-\lambda_2)(Ae-Au)\). Thus there is one crossing, the sign pattern is independent of the two weights, and equal-prior optimal testing just selects the larger even component at low ranks. A rank with zero difference may be assigned either way.

The finite CDF gap satisfies
\[
 \Pr(S_n+E\le D)-\Pr(S_n+U\le D)
   = \sum_j \delta_j\,\Pr(S_n=D-j)
   = \nu_\Delta\Pr(S_n+J=D).
\]
A single crossing implies that its maximum equals total variation. The finite threshold can therefore be chosen at any mode of \(S_n+J\). The \(\delta_j\)'s form a positive concave tent between the two zero endpoints, so they are log-concave; the resulting convolution is log-concave and has no isolated, competing local peaks. Summing the finite CDF difference gives the difference of means; evaluating the half-range weight formula gives the stated \(\nu_\Delta\).

For the asymptotic, Fourier inversion for the centered lattice dice gives the local Gaussian density with uniform absolute error \(O_\Delta(n^{-3/2})\): the centered characteristic function is even, its logarithm is \(-\sigma^2t^2/2+O_\Delta(t^4)\) near zero, and its modulus is uniformly below one away from zero in the fundamental interval. The fixed shift \(J\) gives the same upper bound on the maximum. At an integer nearest \(n(\Delta-1)/2+\mathbb E[J]\) every \(J\)-conditional standardized offset is \(O_\Delta(n^{-1/2})\), so the same value is attained up to \(O_\Delta(n^{-3/2})\).

## Exact checks

All quantities use integer numerators. Check 495 pairs \((\Delta,n)\), finite TV and CDF equality, log-concavity, and 9,403,295 likelihood-ratio comparisons. Four sample odd budgets at each pair also replay the original boundary charges.

```js
function replay(){
 let profiles=0,checks=0;
 const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]+=v*w));return c};
 for(let d=3;d<=17;d++){
   const D=BigInt(d), V=BigInt(d-1), DEN=D*V;
   const e=Array(d).fill(0n),u=Array(d).fill(0n),delta=Array(d-1).fill(0n);
   for(let j=1;j<d;j++){
     e[j]=BigInt(Math.min(2*j,d)-Math.min(2*j-2,d))*V;
     u[j]=D;
     if(j<d-1)delta[j]=BigInt(Math.min(2*j,d))*V-BigInt(j)*D;
   }
   let a=[1n];
   for(let n=0;n<=32;n++){
     const p=mul(a,e),q=mul(a,u),z=mul(a,delta);
     const max=z.reduce((c,w)=>w>c?w:c,0n);
     if(p.reduce((c,v,i)=>c+(v>q[i]?v-q[i]:0n),0n)!==max)throw Error('TV');
     let gap=0n;
     for(let i=0;i<p.length;i++){
       gap+=p[i]-q[i];
       if(gap!==(z[i]??0n))throw Error('CDF');
       for(let j=i+1;j<p.length;j++){
         if(p[i]*q[j]<p[j]*q[i])throw Error('MLR');
         checks++;
       }
     }
     for(let i=1;i<z.length-1;i++)if(z[i]*z[i]<z[i-1]*z[i+1])throw Error('LC');
     for(const k of [0,1,2,13]){
       const K=BigInt(k),M=2n*K+1n;
       let prev=0n;
       for(let j=1;j<d;j++){
         const E=K*D*e[j]+V*u[j],v=BigInt(j);
         const L=M*v,R=D*K+v,cur=L<R?L:R;
         if(E!==(cur-prev)*DEN)throw Error('boundary');
         prev=cur;
       }
     }
     profiles++;
     a=mul(a,Array(d).fill(1n));
   }
 }
 return {profiles,checks};
}
console.log(replay());
```
