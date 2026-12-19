# Shared five-index zero-norm residues at 2 and 3

This closes the primes below 5 for the [joint target map](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md). Let \(h=O-4T\) be the shared index sum and force \(Q=0\) modulo \(p^k\). The exact expression is \(T=T(h)-4P_h(a)\), where \(T(h)=(h^3-h)/6\) and \(P_h(a)=a(19a^2-8ha+h^2)\). The limiting joint fractions are
\[
\boxed{2/15\quad(p=2),\qquad 91/180\quad(p=3).}
\]
The first six joint counts are \(3,6,12,48,160,576\) at 2 and \(9,63,405,3375,30051,269001\) at 3.

## Keep the extra digit of the marked sum

Since the polynomial \(T(h)\) has denominator 6, fixed \(h\bmod p^k\) does not always fix \(T(h)\bmod p^k\). Replacing \(h\) by \(h+jp^k\) has no effect on \(P_h(a)\) at that precision. At 3 it fills the last digit of \(T(h)\), since \(3h^2-1\) is a unit. At 2 it fills the last digit for even \(h\), while for odd \(h\) it has no effect. Thus for 3 count the image of \(P_h\) modulo \(3^{k-1}\) and multiply by three. For 2, if \(h\) is even count the image of \(P_h\) modulo \(2^{\max(0,k-3)}\) and multiply by two; the extra two suppressed digits come from the factor 4. If \(h\) is odd, \(P_h(a)\) has exactly the even image: use \(a=2b\) and the quotient \(P_h(2b)/2\) is a permutation mod 2 with unit derivative. Therefore the odd-\(h\) target count is \(2^{\max(0,k-3)}\).

## Binary Hilbert function

For \(v=v_2(h)\), inputs with valuation \(j<v\) give values of exact valuation \(3j\), and all units at that scale occur: divide by \(2^{3j}\) and the rescaled cubic is a permutation of the odd class with unit derivative. For the remaining inputs scale \(a,h\) by \(2^v\), leaving a unit sum and the even image just proved. Average over \(v\ge1\) to get the even-sum contribution \((1/8)(1/2+\sum_{j\ge1}16^{-j})=17/240\); odd sums contribute \(1/16\). The sum is \(2/15\).

## Ternary Hilbert function

For a unit sum \(H\), \(P_H(a)\bmod3=a(a-H)^2\). Its two output classes both have regular roots (take \(a=0,-H\)), so both full cylinders lift. For \(v=v_3(h)>0\), use a low input with valuation \(j<v\) and divide the output by \(3^{3j}\). In the resulting unit-input problem the new sum has valuation \(d=v-j\).

* If \(d\ge2\), the two unit classes each fill one cylinder modulo 9: substituting \(b=b_0+3t\) and subtracting its value at \(b_0\), the difference divided by 9 has unit linear term and all higher coefficients divisible by 3.
* If \(d=1\), write the new sum as \(3H\). The class \(b=-H\bmod3\) again fills one cylinder modulo 9. For \(b=H+3t\), the output is \(4H^3+27(19t^3+11Ht^2+2H^2t)\). The inner cubic has exactly two image classes mod 3 and both have regular preimages \(t=0,-H\), so those two depth-four cylinders fill.
* Inputs with \(v_3(a)\ge v\) scale to the unit-sum law. Up to the modulus zero, these strata have disjoint valuations.

Average over \(v\). Unit sums contribute \(4/9\). The \(d\ge2\) strata contribute \(1/40\), those with \(d=1\) contribute \(11/360\), and the final rescaled unit-sum stratum for \(v\ge1\) contributes \(1/180\). This totals \(91/180\).

Together with the [7 and 19 laws](https://github.com/eliottcassidy2000/math/blob/7d465ec0974e03a384138a7f819fdc5ee031cc81/research/hadamard-pollock-shared-target-prime-power-exceptions-seven-nineteen.md) and the generic collision-conic formula, these are prime-power counts for the entire zero-norm joint chart. CRT preserves the extra digits by imposing the lifted sum modulo \(p^{k+1}\) where needed. These results are about congruences, not positivity or height coverage.

```js
{
const trace=[];
function G(m,v){
 let z=0;
 for(let j=0;j<v&&3*j<m;j++)z+=2**(m-3*j-1);
 return z+2**Math.max(0,m-3*v-1);
}
for(let k=1;k<=8;k++){
 const M=2**k, mod=x=>(x%M+M)%M,T=x=>(x*x*x-x)/6;
 let total=0;
 for(let h=0;h<M;h++){
  const S=new Set;
  for(const H of [h,h+M])for(let a=0;a<M;a++)S.add(mod(T(H)-4*a*(19*a*a-8*H*a+H*H)));
  let v=0,w=h;
  if(w===0)v=k;else while(!(w%2)){v++;w/=2;}
  const n=h%2?2**Math.max(0,k-3):2*G(Math.max(0,k-3),v);
  if(S.size!==n)throw Error([k,h,S.size,n]);
  total+=n;
 }
 if(k<7)trace.push(total);
}
if(trace.join()!=='3,6,12,48,160,576')throw Error('binary totals');
}
{
const trace=[];
function C3(m,v){
 let count=0;
 for(let j=0;j<v&&3*j<m;j++){
 const u=m-3*j,R=3**Math.max(0,u-2);
 count+=v-j>=2?2*R:R+(u<=3?1:2*3**(u-4));
 }
 return count+(m<=3*v?1:2*3**(m-3*v-1));
}
for(let k=1;k<=6;k++){
 const M=3**k,mod=x=>(x%M+M)%M,T=x=>(x*x*x-x)/6;
 let total=0;
 for(let h=0;h<M;h++){
  let v=0,w=h;if(!w)v=k;else while(w%3===0){v++;w/=3;}
  const S=new Set;
  for(let b=0;b<3;b++)for(let a=0;a<M;a++){const H=h+b*M;S.add(mod(T(H)-4*a*(19*a*a-8*H*a+H*H)));}
  const n=3*C3(k-1,v);
  if(S.size!==n)throw Error([k,h,v,S.size,n]);
  total+=n;
 }
 trace.push(total);
}
if(trace.join()!=='9,63,405,3375,30051,269001')throw Error('ternary totals');
}
```
