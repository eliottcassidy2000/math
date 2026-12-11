# Sharp nonpermutive frontier rates for binary, ternary, and five-symbol gates

Continue [Gauss's prime-frontier dichotomy](https://github.com/eliottcassidy2000/math/commit/a84552c7286b13d05151936b8c99aaac6b30770e) and our [overlap-tail formulation](prime_gate_frontier_radius_one_classification_and_overlap_tail_20261211.md). Fix radius \(R\ge1\). Among gates with at least one nonpermutive farthest-input slice, the largest possible spectral radius of the fastest-edge difference matrix is
\[
 \begin{array}{c|c|c}
 p&\rho_{\max}&\text{number of maximizing labeled gates}\\\hline
 2&1-2^{1-R}&M\,2^M\\
 3&1-3^{-R}&18M\,6^{M-1}\\
 5&1-\dfrac{3-\sqrt5}{2\cdot5^R}&200M\,10^{M-1}
 \end{array}
 \qquad(M=p^{R-1}).
\]
These determine the bottleneck in the fastest-edge test at these alphabets, not the asymptotic typical period of every maximizing gate.

For \(p=2,3,5\) fold increments \(a,-a\) into one class. The maximal row sums of powers of the nonnegative matrix are unchanged: starting with the all-ones vector, every iterate is invariant under reversal of increments. Hence the folded spectral radius is exactly the original one. The folded matrix is the average over the \(M\) slices, each normalized by \(p\).

At \(p=2\) there is one folded class, and a constant slice loses all its transitions. Thus exactly one bad slice is optimal; the remaining permutations and the constant each have two choices. At \(p=3\) there is again one class. A nonpermutation loses at least one out of three transitions, with equality exactly for fibers of sizes 2 and 1. There are 18 such slices and six permutations. This proves the first two lines.

## The five-symbol extremum really is a two-state phenomenon

Use unnormalized \(2\times2\) folded matrices. A permutation slice has all row and column sums 5: each class consists of the five unordered edges of one cyclic separation, and a vertex permutation permutes the ten edges. It follows that a permutation matrix of slice counts is \(5I\) plus a nonnegative multiple of the swap-minus-identity matrix. Its Euclidean operator norm is 5.

For the 40 possible **nonpermutation** slice matrices, direct integer checking gives
\[
 \|A\|_2\le 19/4,\qquad
 \rho(A)\le\mu=(7+\sqrt5)/2.
\]
The second bound is attained precisely by \(\left(\begin{smallmatrix}3&1\\1&4\end{smallmatrix}\right)\) and its simultaneous row/column swap, 100 slices for each. The exact replay below checks both inequalities without testing real eigenvalues numerically.

If there are at least two nonpermutation slices, the norm of the sum of all matrices is at most \(5M-1/2<5(M-1)+\mu\). Such a mixture is strictly suboptimal. With precisely one bad matrix \(A=\left(\begin{smallmatrix}u&v\\w&x\end{smallmatrix}\right)\), write the sum as \(5(M-1)I+A+s(\text{swap}-I)\), \(s\ge0\). Before the scalar shift, the larger eigenvalue as a function of \(s\) is
\[
 \frac{u+x}{2}-s+\sqrt{(u-x)^2/4+(v+s)(w+s)} .
\]
Its monotonicity has constant sign, since the derivative test compares \((v-w)^2\) with \((u-x)^2\), independent of \(s\). Its maximum on \(s\ge0\) is therefore bounded by the larger of its value at zero and its limit \((u+v+w+x)/2\). The latter is at most \(9/2<\mu\) because a nonpermutation collapses at least one unordered edge. For a maximizing \(A\) the derivative is strictly negative, forcing \(s=0\). Thus all other slices preserve the cyclic separation classes, i.e. are the ten dihedral permutations \(u\mapsto\pm u+b\). They attain the claimed bound with the one exceptional slice. Divide by \(5M\) and count choices.

## Small exact replay

```javascript
let types=new Set, good={};
function sign(a,b){ // sign(a+b*sqrt(5)); only nonnegativity is used
 if(a>=0&&b>=0)return a||b?1:0;
 if(a<=0&&b<=0)return -1;
 if(a>0)return a*a>5*b*b?1:-1;
 return 5*b*b>a*a?1:-1;
}
for(let w=0;w<3125;w++){
 let n=w,g=[]; for(let k=0;k<5;k++){g.push(n%5);n=Math.floor(n/5);}
 if(new Set(g).size===5)continue;
 let A=[0,0,0,0];
 for(let a=1;a<=2;a++)for(let u=0;u<5;u++){
  const d=(g[(u+a)%5]-g[u]+5)%5;if(d)A[2*(a-1)+Math.min(d,5-d)-1]++;
 }
 const key=A.join(",");types.add(key);
 const [a,b,c,d]=A,x=361-16*(a*a+c*c),y=361-16*(b*b+d*d),z=16*(a*b+c*d);
 if(x<0||y<0||x*y<z*z)throw Error("norm");
 const B=7-a-d,J=7*B+2*(a*d-b*c-11);
 if(a>4||d>4||sign(J,B)<0)throw Error("spectral");
 if(!B&&!J)good[key]=(good[key]||0)+1;
}
if(types.size!==40||good["3,1,1,4"]!==100||good["4,1,1,3"]!==100||Object.keys(good).length!==2)throw Error("census");
console.log(types.size,good);
```
