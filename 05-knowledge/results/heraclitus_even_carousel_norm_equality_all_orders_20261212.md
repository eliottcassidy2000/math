# Equality in the even balanced carousel norm at every order

[Hadamard's odd-cut comparator](https://github.com/eliottcassidy2000/math/commit/24ae4aa49530b52e5ebcca2dec4fe99bf669023e) gives the all-order norm and moment bounds. [Euler's separate fourth-moment argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797053345691309) classifies simultaneous moment maximizers. Here we prove that **norm alone** forces the same classification. An explicit penalty for missing nonzero degree survives in the leading spectral coefficient of the comparator.

For every even \(n=2m\ge4\), the maximizers of the operator norm on the balanced real skew box are, up to relabeling:
- the antipodal-zero even carousel;
- when \(m\) is odd, additionally the two-fold independent blow-up of the odd carousel (its partners are identical, not opposite).

They all have norm \(\Lambda=2\cot(\pi/n)\). In particular there are no extra norm-only extremizers with a nonmatching zero graph, and no extra fractional fields on the convex faces.

## Keep the actual first column

At an integral balanced vertex let column \(j\) have \(2r_j\) nonzero entries, so \(0\le r_j\le m-1\). Its absolute sorted first iterate is exactly \(w_{2r_j}\), the indicator of the first \(2r_j\) coordinates. With \(M\) the even comparator, further iteration gives
\[
 \|(A^k e_j)\|_2^2\le \|M^{k-1}w_{2r_j}\|_2^2.
\]
This is the weak-majorization statement of the comparator inductively applied starting after the first iterate. Unlike replacing all columns by the same benchmark, it retains every missing degree. Since \(w_{2r}\) is paired-constant, the signed correction to \(M\) kills it and all later iterates. On paired-constant vectors the transfer is \(2L\), where \(L=K_m\) is the ordinary Fang–Huang comparator. Let \(u_r\) be the first-\(r\) indicator in dimension \(m\).

Set \(\alpha=\pi/(2m)\). The signed permutation from [Fang–Huang, Section 3](https://arxiv.org/html/2608.06238v1#S3) identifies \(L^2\) with \(-T_m^2\) for the ordinary transitive skew sign matrix \(T_m\). In \(L\)-order, the top complex mode and its conjugate can be read as the complex list
\[
    1,\ e^{-i\pi/m},\ e^{i\pi/m},\ e^{-2i\pi/m},\ e^{2i\pi/m},\ldots .
\]
For a direct indexing check, the entry at index \(i=0,\ldots,m-1\) is \((-1)^i\exp(i\pi\sigma(i)/m)\) with \(\sigma(i)=i/2\) when \(i\) is even and \(m-1-(i-1)/2\) when odd. The first \(r\) phasors are consecutive points of spacing \(\pi/m\) in some order. Their sum has absolute value \(\sin(r\alpha)/\sin\alpha\). These conjugate normalized modes are orthogonal (the squared phases are all \(m\)-th roots), so if \(P\) is the orthogonal projection onto their real plane,
\[
 \|Pu_r\|^2=\frac{2}{m}\frac{\sin^2(r\alpha)}{\sin^2\alpha}.
\]
There are two coordinates per pair and \(\Lambda=2\cot\alpha\). It follows that the normalized comparison column has limit
\[
 \lim_{k\to\infty}\frac{\|M^{k-1}w_{2r}\|^2}{\Lambda^{2k}}
        =\frac{\sin^2(r\alpha)}{m\cos^2\alpha}.
\]
This is at most \(1/m\), and is strictly less unless \(r=m-1\).

If the norm equals \(\Lambda\), its top singular value occurs at least twice by skew symmetry. Consequently the normalized trace \(\operatorname{tr}|A|^{2k}/\Lambda^{2k}\) tends to an integer at least two. The column bounds limit its limsup to the sum of the displayed limits, at most \(2m/m=2\), with strict inequality if **any** column has \(r_j<m-1\). Therefore all zero degrees are one: the zero graph is a perfect matching.

## From the matching to the maximum face

Now use [Kaczynski's equality classification for the matching model](https://github.com/eliottcassidy2000/math/commit/cbda25fbb8996bd8f25bd8c18027fafe7ec73618): equality gives paired equal projective directions, uniformly spaced, all off-pair signs saturated according to their ordered determinants. Undo the individual signs and write \(b_i\in\{-2,0,2\}\) for the two-sign sum in pair \(i\). Balance says \(T_m b=0\). For even \(m\) the transitive matrix is invertible, so all sums are zero and the partners are opposite. For odd \(m\), its kernel is the alternating line, hence either all sums vanish or they are all alternating \(2,-2,\ldots\). The latter is the doubled odd carousel. These cases are visibly distinct by their zero partners' rows.

A fractional field with the maximal norm would admit a convex decomposition into balanced integral vertices. Fix maximizing orthonormal partners \(u,v\). The shared linear functional \(u^t A v\) is no larger than \(\Lambda\) on each summand, so every summand attains it. For each matching-model equality summand the top complex plane is simple and the common phases of \(u,v\) identify the paired projective direction classes; they therefore fix the same missing matching and the sign of every other entry. Thus the summands coincide, proving the assertion for the whole box.

The column calculation also furnishes a quantitative exclusion. Define
\[
 \Delta=2-\sum_j \frac{\sin^2(r_j\alpha)}{m\cos^2\alpha}.
\]
Let \(\rho<1\) denote the ratio of the next smaller comparison singular value to \(\Lambda\) (take zero if absent). The discarded projection contributes at most \(2E\Lambda^{-2}\rho^{2k-2}\), where \(E\) is the number of supported unordered edges. For any \(k\ge2\) making this at most \(\Delta/2\), paired leading singular values give
\[
 \|A\|/\Lambda\le (1-\Delta/4)^{1/(2k)}.
\]
This bound uses the actual degree losses; it is not a gap claim for arbitrary small continuous perturbations.

The historical cue was [S95's skew/Cartan notebook](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1), which separated a fourth-trace read from a scalar cycle count. The distinction here is norm versus a finite moment: the leading coefficient of all iterates, not equality of a single finite trace, detects the support defect.

The literal replay verifies the signed square comparison entrywise at 42,924 entries through \(m=50\); the projection and equality arguments above are uniform in \(m\).

```js
let entries=0;
for(let m=2;m<=50;m++){
 const T=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>Math.sign(j-i)));
 const L=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i+j<m-1?1:i+j===m-1?0:((i+j-m)&1)?-1:1));
 const s=i=>i%2===0?i/2:m-1-(i-1)/2;
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
   let a=0,b=0;
   for(let k=0;k<m;k++){a+=L[i][k]*L[k][j];b+=T[s(i)][k]*T[s(j)][k];}
   if(a!==((i+j)%2?-1:1)*b)throw Error([m,i,j]);
   entries++;
 }
}
console.log({entries});
```
