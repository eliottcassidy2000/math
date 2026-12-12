# Closing the chart-4-first quadratic child in the shallow-exact Pollock chart

**Local exclusion.** In the mixed unramified \((1:3),(1:6)\) rational-sextuple chart, assume the shallower read has exact primitive order six and the deeper read has order seven or eight. The last quadratic child cannot clear with chart 4 first. With the [common-disc exclusion](./cauchy_pollock_shallow_exact_no_common_terminal_20261212.md), [first-split classification](./cauchy_pollock_shallow_exact_first_split_quadratic_20261212.md), and [other quadratic-child exclusions](./cauchy_pollock_quadratic_child_simultaneous_terminal_closed_20261212.md), this excludes the stated shallow-exact branch at any depth. It does not exclude profiles where the shallower read itself has primitive surplus, nor prove Pollock.

## The three marked disks

Use the nine-point quadratic child and the no-second-split description from the preceding quadratic-child paper. Each of the nine chart-2/chart-4 label pairs occurs once, and the local Hasse orders are at most four, one of them exactly three. At the first mixed terminal let \(Y\) be integral chart 4, and \(X\) the cleared but still nonintegral chart-2 read. In the chosen coordinates all coefficients are integral in the unramified valuation ring. In particular, for the three actual chart-2 marks write \(\xi_i\), with \(\sum_i\bar\xi_i=1\) (they reduce to the roots of \(H_2(T)=T^3-T^2+2\)). On all points \(X\) reads
\[
  X(x_i)=C+3^h v\,\xi_i
\]
with \(h\ge1\), \(C\) integral and \(v\) a fixed unit. The bars denote reduction modulo 3.

Each occupied digit fixes an integral chart-4 mark in residue. Frobenius squared cycles those three marks, so no occupied digit is fixed and the at-most-four digits allowed by \(\bar X-\bar C\) consist of exactly one orbit of three. Each digit \(z\) therefore contains three points, one for each chart-2 mark, all with one exact chart-4 value. Let \(V\) be the monic cubic with the three digits as roots. All its roots are simple. Since multiplicities of \(\bar X-\bar C\) are equal across this orbit and \(\deg\bar X\le4\), they are all simple, and
\[
 \bar X-\bar C=LV,\qquad \deg L\le1.
\]

## Divided derivative and the sum of offsets

At each digit \(\bar Y-\bar Y(z)\) has a triple root. For \(\deg\bar Y\le4\), its second Hasse derivative is the constant quadratic coefficient in characteristic three, so that coefficient is zero. Its first derivative is now a pure cube plus a constant; three distinct roots force it to vanish identically. The three different chart-4 marks rule out a constant. Consequently \(\bar Y=A Z^3+B\) with \(A\ne0\).

Let \(l\ge1\) count physical digits from the split's parent normalization to this scale. If the inherited order of \(Y\) is 3, its present clearance from the parent is \(3l\), because its third coefficient is a unit before scaling and \(\bar Y\) now has degree three. If the inherited order is 4, clearance is strictly less than \(4l\), because the unit fourth coefficient cannot survive in \(\bar Y\). Either way all present terms of degree at least five are divisible by nine. Hence
\[
 D=\overline{Y'/3}
\]
is well-defined, has degree at most three, and has quadratic coefficient \(A\ne0\).

For any lift \(w\) of an occupied digit \(z\), factor \(Y-Y_z\) monically by its three actual roots \(x_i\) in that disk, where \(Y_z\) is the common chart-4 value. The quotient reduces to the constant \(A\). Write \(x_i=w+3e_i\). Evaluating the derivative of the product at \(w\) gives \(D(z)=0\), since the three-root factor and its first derivative at \(w\) are divisible by \(27\) and \(9\), respectively. The second Hasse coefficient of the factor at \(w\) is \(-3\sum e_i\); the other product-rule terms vanish modulo nine. It follows that
\[
 D'(z)=-2A\sum_i\bar e_i .
\]
These calculations can be made in a common unramified extension containing the lifts. Because \(D\) has three distinct roots and a nonzero quadratic coefficient, it has degree exactly three and is \(cV\) for a unit residue \(c\). In particular \(D'(z)\ne0\). This forces the **normalized quartic coefficient of \(Y\) to have valuation exactly one**.

The simple roots in \(\bar X-\bar C\) give unit divided differences between any two arguments in each occupied disk. If \(h\ge2\), then all \(x_i\) are congruent modulo nine in each disk; all three \(e_i\) would be congruent modulo three and their sum would be zero there, contradicting \(D'(z)\ne0\). Thus \(h=1\). Taylor-expand \(X(w+3e_i)\) modulo nine, sum the three identities and use \(C-X(w)\equiv0\pmod3\). This gives
\[
 \bar X'(z)\sum_i\bar e_i=\bar v\sum_i\bar\xi_i=\bar v .
\]
Multiplying by the divided-derivative identity yields the nonzero constant relation
\[
 (V'(z))^2 L(z)
    =-2A\,\bar v/c
 \quad\text{at each of the three roots of }V.
\]
The coefficient of \(Z^2\) in \(V\) is nonzero, since it is \(A/c\); thus \(V'\) is a genuinely nonconstant affine polynomial. If \(L\) were constant, \((V')^2L\) could not take one nonzero constant at three distinct roots. Therefore **chart 2 must have a genuine quartic reduction**, and has inherited order four. Equivalently, in a shifted coordinate where \(V=Z^3+aZ^2+b\), the inverse square of \(V'\) on \(V=0\) is proportional to \(Z+a\), which is the forced affine quotient.

## Contradiction with the exact parent

Since chart 2 requires order four, the exact sextic on the parent is chart 4. Its parent reduction minus its common value is a scalar multiple of the cube of the quadratic split polynomial, by the two saturated triple digits. In characteristic three its fourth Hasse coefficient vanishes identically. At any center in the chosen child the lifted fourth Hasse coefficient is therefore divisible by three *before* scaling. With the actual clearance \(3l\) from this exact-cubic child, the normalized coefficient in degree four is divisible by \(3^{l+1}\), hence by nine. This contradicts the valuation exactly one forced by \(D=cV\).

The separating information is the sum of the offsets **inside** each chart-4 disk, transported once by the chart-2 derivative and once by the divided chart-4 derivative. A residue orbit count alone does not see it.

## Replay

The first check tests the forced nonconstant affine quotient across all 216 monic irreducible cubics over \(\mathbb F_9\) having nonzero quadratic coefficient, and 17,280 nonzero affine choices. The second checks the factored mod-nine derivative identities on 486 small lifts. The argument above does not require enumeration.


```js
const m3=x=>(x%3+3)%3;
const add=(x,y)=>m3(x%3+y%3)+3*m3((x/3|0)+(y/3|0));
const mul=(x,y)=>m3((x%3)*(y%3)-(x/3|0)*(y/3|0))
 +3*m3((x%3)*(y/3|0)+(x/3|0)*(y%3));
const opp=x=>mul(2,x);
const evalP=(f,z)=>f.reduceRight((a,b)=>add(mul(a,z),b),0);
function rem(f,g){
 let h=f.slice();for(let j=h.length-1;j>=3;j--){
  const a=h[j];
  for(let i=0;i<4;i++)h[j-3+i]=add(h[j-3+i],opp(mul(a,g[i])));
 }return h.slice(0,3);
}
let cubics=0, affine=0, passing=0;
for(let a=1;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++){
 const V=[c,b,a,1];
 if(Array.from({length:9},(_,z)=>evalP(V,z)).includes(0))continue;
 cubics++;
 const w=mul(2,a);
 for(let l=0;l<9;l++)for(let r=0;r<9;r++)if(l||r){
  const f=[mul(mul(b,b),r),add(mul(mul(b,b),l),mul(mul(2,mul(b,w)),r)),
           add(mul(mul(2,mul(b,w)),l),mul(mul(w,w),r)),mul(mul(w,w),l)];
  const [s,u,v]=rem(f,V);affine++;
  if(s&&!u&&!v){if(!l)throw Error('constant quotient passed');passing++;}
 }
}
const mod9=x=>(x%9+9)%9;
let lifts=0;
for(let z=0;z<3;z++)for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)
for(const lead of [1,2])for(let u=0;u<3;u++){
 const s=[a,b,c],f=[1];for(const r of s){
  f.push(0);for(let k=f.length-1;k>=0;k--)f[k]=mod9((f[k-1]||0)-(z+3*r)*f[k]);
 }
 const q=[lead,3*u],G=[0,0,0,0,0];for(let i=0;i<f.length;i++)for(let j=0;j<q.length;j++)G[i+j]=mod9(G[i+j]+f[i]*q[j]);
 const H2=mod9(G[2]+3*z*G[3]+6*z*z*G[4]);const der=mod9(G[1]+2*z*G[2]+3*z*z*G[3]+4*z*z*z*G[4]);
 if(der!==0||H2!==mod9(-3*lead*(a+b+c)))throw Error('Hasse identity');
 lifts++;
}
console.log({cubics,affine,passing,lifts});
```
