# Exact four-jet Smith spectrum and the reflected precision clock

This extends [Weil's three-jet Smith formulas](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md) and [the single cut-off test](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md). It is an ordinary marked local calculation, not the arithmetic transfer of the mixed-family maps.

On \(t\) jets write \(A(k)\) for multiplication by \((q+g)^k\), with \(k\ge t-1\). Let \(S_r(k)\) be the minimum valuation of an \(r\)-minor. Write
\[
 S_r(k)=r(k-t+r)+\delta_r(k).
\]
The correction \(\delta_r\) is the minimum, over row and column index sets \(R,C\) of size \(r\), of
\[
 r(t-r)+\sum C-\sum R+v_q\det B(k)_{R,C},
 \qquad B(k)_{ij}=\binom{k}{i-j}.
\]
All indices are zero-based and binomials of negative lower order are zero. This comes from pulling the powers of q out of each row and column. The offset is nonnegative, and a principal minor gives \(0\le\delta_r\le r(t-r)\). Only the bottom-left corner has offset zero, so the carry-free formula for any given \(r\) holds **if and only if** Weil's corner determinant is a q-unit, at every prime, not just primes beyond the factorial range.

### Reflection symmetry and genuine finite periodicity

Use the same correction formula at negative \(k\), by generalized binomial coefficients. Since \(B(-k)=B(k)^{-1}\) on the truncated jets, and \(\det B=1\), complementary minors give
\[
                 \delta_r(k)=\delta_{t-r}(-k).
\]
In the complementary minor of the inverse, the new rows are \(C^c\) and columns \(R^c\). The difference of the index sums is unchanged, so this equality includes the q-power offset, not just the binomial determinant.

All the corrections at a fixed \(t\ge2\) have a common period dividing
\[
    q^{\,\lfloor t^2/4\rfloor+\lfloor\log_q(t-1)\rfloor}.
\]
Indeed, only valuations up to \(\lfloor t^2/4\rfloor\) matter by the diagonal upper bound. Vandermonde's identity and \(v_q\binom{q^M}{j}\ge M-\lfloor\log_q(t-1)\rfloor\) for \(1\le j<t\) give the claimed entrywise congruence for \(B(k+q^M)\), also at negative integer \(k\). This is a period for the **correction vector**, not for the growing Smith exponents themselves.

### All primes and all powers on four jets

Put \(v=v_q\), \(\binom{a}{j}=B_j(a)\). On \(t=4\) the exact formulas are
\[
\begin{aligned}
 \delta_1(k)&=\min_{0\le j\le3}\{3-j+v(B_j(k))\},\\
 \delta_2(k)&=\min\Bigl\{
 v(k^2(k^2-1)/12),\
 1+v(k(k^2-1)/3),\
 2+v(B_2(k)),\
 2+v(B_2(k+1)),\
 3+v(k),\ 4\Bigr\},\\
 \delta_3(k)&=\delta_1(-k),\qquad \delta_4(k)=0.
\end{aligned}
\]
For the middle divisor, the nonzero binomial minors by offset \(0,1,2,3,4\), up to sign and repetition, are \(B_2^2-B_1B_3\), \(B_1B_2-B_3\), the three values \(B_2,B_1^2-B_2,B_1^2\), then \(B_1,1\). This list comes from the six row pairs and six column pairs. At offset 2, the third value is redundant by the valuation triangle inequality. Substitution gives the stated polynomials. The four Smith exponents are consecutive differences of the \(S_r\)'s, starting from \(S_0=0\). For example at \(q=5\), powers 4 and 5 on **four** jets have exponents respectively \((1,4,5,6)\) and \((3,5,5,7)\).

The reflection keeps track of which end of the invariant-factor list responds to changing the sign of the shortening power. It is independent of [the ramified packet splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md), which changes the packet lengths before this calculation. Neither operation replaces checking the actual marked endpoint.

Replay: all minors for \(q=2,3,5,7,11,13\) and \(3\le k\le50\) agree with the formulas (288 cases).

```js

const bin=(x,j)=>{let a=1n;for(let i=1;i<=j;i++)a=a*(x-BigInt(i)+1n)/BigInt(i);return a;};
function predict(q,k){
 const v=x=>{if(!x)return Infinity;let e=0;while(x%q===0n)x/=q,e++;return e;};
 const d1=x=>Math.min(...[0,1,2,3].map(j=>3-j+v(bin(x,j))));
 const d2=Math.min(v(k*k*(k*k-1n)/12n),1+v(k*(k*k-1n)/3n),2+v(bin(k,2)),2+v(bin(k+1n,2)),3+v(k),4);
 const m=Number(k);return [m-3+d1(k),2*m-4+d2,3*m-3+d1(-k),4*m];
}
const subsets=(n,r,i=0)=>r===0?[[]]:Array.from({length:n-i-r+1},(_,j)=>i+j).flatMap(j=>subsets(n,r-1,j+1).map(t=>[j,...t]));
const det=M=>M.length?M[0].reduce((s,x,j)=>s+BigInt(j%2?-1:1)*x*det(M.slice(1).map(R=>R.filter((_,a)=>a!==j))),0n):1n;
function actual(q,k){
 const v=x=>{if(!x)return Infinity;let i=0;while(x%q===0n)x/=q,i++;return i;};
 return [1,2,3,4].map(r=>Math.min(...subsets(4,r).flatMap(R=>subsets(4,r).map(C=>v(det(R.map(i=>C.map(j=>i<j?0n:bin(k,i-j)*q**(k+BigInt(j-i))))))))));
}
let done=0;for(let q of [2n,3n,5n,7n,11n,13n])for(let k=3n;k<=50n;k++){if(String(predict(q,k))!==String(actual(q,k)))throw Error([q,k]);done++;}

console.log(done);
```
