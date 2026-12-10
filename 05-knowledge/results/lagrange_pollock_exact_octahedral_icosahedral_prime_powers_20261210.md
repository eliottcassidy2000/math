# Exact prime-power obstructions for octahedral and icosahedral pair sums

With nonnegative indices, the **only prime powers** that are sums of two octahedral numbers are
\[
                         \boxed{2,7,19,25,2401}.
\]
For the icosahedral pair \(N=I_a+I_b>0\), the **only prime powers of \(27N-8\)** are
\[
                    \boxed{19,\ 343},\qquad N=1,\ 13.
\]
With both indices positive omit 19 from the octahedral list and omit \(N=1\) from the icosahedral list. This strengthens the [prime and large-base tower obstructions](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_pollock_prime_and_prime_power_pair_obstructions_20261210.md): the remaining small-base cases also close. The parallel [Pell calculation](https://github.com/eliottcassidy2000/math/commit/41db24088273630406ea1d9116e6d6bc734041d2) reaches the icosahedral list for primes above 5 and the octahedral exclusions for primes at least 11. The proofs here include the small-prime rails and give a shared odd-factor argument for both companion sequences. It is an integer restriction compatible with [full congruence coverage](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f).

## 1. A small odd-factor lemma for Pell sequences

Put \(P_j(u)=2T_j(u/2)\), so \(P_j(v+v^{-1})=v^j+v^{-j}\) and \(P_{j+1}=uP_j-P_{j-1}\). For odd \(q\) the polynomial \(P_q(u)/u\) belongs to \(\mathbb Z[u^2]\) with constant term \((-1)^{(q-1)/2}q\): this follows by applying the recurrence at zero to \(P_{2r}\) and to \(P'_{2r+1}\). For \(u=v+v^{-1}\ge3\) and odd \(q\ge3\), \(P_q(u)/u>q\), since \(v>2\) and \(v^{q-1}/(1+v^{-2})>q\).

Consequently, for an odd prime \(q\), if \(x>1\) and \(c^2\) is a positive integer with \(cx\ge3\), then
\[
                 x\frac{P_q(cx)}{cx}
\]
cannot be a prime power. If it were a power of \(p\), then \(x\) and the displayed quotient would be powers of that same prime. Reducing the quotient modulo \(x^2\) gives \(\pm q\), so \(p=q\) and the quotient has \(p\)-adic valuation exactly one. It would equal \(q\), contradicting the strict inequality. This is an elementary substitute for a primitive-divisor theorem in the specific rails below.

## 2. The octahedral list

Here \(x,y\ge0\) are the original indices; put \(s=x+y\), \(z=x-y\), and \(N=p^h\). Then
\[
 3p^h=sB,\qquad B=2(s^2-3xy)+1=\frac{s^2+3z^2}{2}+1.
\]
The positive cases \(s\le3\) give exactly the prime powers \(2,7,19\). For \(p=2\), \(B\) is odd so \(s=d2^h\) with \(d=1,3\). Then \(dB=3\); \(B=1\) is impossible at \(s>0\), and \(B=3\) forces \(s\le2\), giving 2. For \(p=3\) one has \(s=3^j\). At \(s\ge3\) the interval \(1/2+1/s^2\le B/s^2\le2+1/s^2\) allows only the power 1 for \(3^{h+1-3j}\). Then \(3z^2=s^2-2\), impossible modulo 3.

For \(p\ge5\) and \(s>3\), write \(s=d p^j\) with \(j\ge1\), \(d\in\{1,3\}\). The same interval bounds \((3/d^3)p^{h-3j}\). With \(d=1\), the only surviving choice is \(p=5,\ h=3j-1\). With \(d=3\), the only choices are \(p\in\{5,7,11,13,17\},\ h=3j+1\). In the latter case,
\[
                     3z^2=(2p-9)p^{2j}-2.
\]
For \(p=5,13,17\) the right side is 7 modulo 8, impossible for \(3z^2\); for \(p=11\) the right side is \(-2\) modulo 13, requiring \(z^2=8\bmod13\), also impossible. The two remaining cases are
\[
 5X^2-3z^2=2,\quad X=
 \begin{cases}5^{j-1}&(d=1,\ p=5),\\7^j&(d=3,\ p=7).\end{cases}
\]

All positive \(X\) on this rail, with \(z\) taken nonnegative, are
\[
 X=a_r=\frac{\beta^{2r+1}+\beta^{-(2r+1)}}{\beta+\beta^{-1}},\quad
 \beta=(\sqrt5+\sqrt3)/\sqrt2,\quad r\ge0.
\]
For completeness, \(w=X\sqrt5+z\sqrt3\) has conjugate value \(2/w\) under \(z\mapsto-z\). Multiplying by \(4\pm\sqrt{15}\) preserves the integral coefficients and the equation. Reduce \(w\) to \([\sqrt5-\sqrt3,\sqrt5+\sqrt3)\) by these multiplications. On this interval \((w+2/w)/(2\sqrt5)\le1\), so the reduced positive integer \(X\) is 1. This gives the stated sequence, beginning \(1,7,55\), with recurrence \(a_{r+1}=8a_r-a_{r-1}\).

If \(a_r>1\) is a prime power, \(2r+1\) is prime, by the odd-factor lemma with \(c=\sqrt{10}\) and \(x=a_{(m-1)/2}>1\) for a proper odd factor \(m>1\). Modulo 5 the recurrence gives \(a_r=(-1)^r(1+2r)\), so a power of 5 with \(a_r>1\) would require \(2r+1=5\), but \(a_2=55\). The value \(X=1\) therefore gives precisely \(j=1\), \(N=25\). Modulo 7 the recurrence gives zeros exactly at \(r\equiv1,4\bmod6\), so a power of 7 requires \(2r+1=3\), yielding \(X=7\), \(j=1\), \(N=2401\). Witnesses for the whole list in order are \((1,1),(2,1),(3,0),(3,2),(15,6)\).

## 3. The shifted icosahedral list

Here \(x=3a-1,\ y=3b-1\) (in this section \(a,b\) are indices), so \(x,y\ge-1\) and \(x,y\equiv-1\bmod3\). Let \(s=x+y>0,\ z=x-y\). For \(27N-8=p^h\) the divisor equation is
\[
 2p^h=s\{5(s^2-3xy)+3\},\qquad
 \frac54+\frac3{s^2}\le \frac{2p^h}{s^3}
                        \le 5+\frac{15}{s}+\frac{18}{s^2}.
\]
The upper bound uses \(xy\ge-(s+1)\), so zero original indices are included. The case \(p=3\) is impossible. If \(p\) is odd write \(s=d p^j,\ d=1,2\). For \(j=0\), \(s\equiv1\bmod3\) forces \(s=1\), giving \(N=1\) and \(p^h=19\).

At \(j\ge1\), \(d=1\) forces \(h=3j\) by the displayed interval. At \(d=2\) the only possible exponent \(h-3j\) is 1, except potentially \(p=5,j=1,h=5\); that exception gives \(5^5\not\equiv19\bmod27\). To see the restriction, the left-hand expression is now \(p^{h-3j}/4\), so exponents at most 0 are too small; exponents at least 2 are too large when \(p\ge7\) or \(j\ge2\), and the same interval excludes exponent 3 or higher at \(p=5,j=1\). Exponent 1 requires \(p<23\), and \(2p^j\equiv1\bmod3\) further limits \(p\) to \(5,11,17\). For these cases \(z=2w\) and
\[
 15w^2=(p-5)p^{2j}-3 .
\]
The right side is negative at 5, nonzero modulo 5 at 11, and is 1 modulo 8 at 17, requiring \(w^2\equiv7\bmod8\). Thus all are impossible.

For \(p=2\), \(s=2^j\), \(j\) is even by \(s\equiv1\bmod3\), and \(h\equiv12\bmod18\) since \(2^h\equiv19\bmod27\). Thus \(h+1-3j\) is odd. For \(s=1\) the answer was 19, and for \(s=4\) the factor \(2^{h+1-3j}\ge2^7\) is too large. For \(s\ge16\) the interval allows only 2 with an odd exponent, so again \(h=3j\) and \(s=p^j\).

On the surviving rail \(h=3j\), substitution gives \(s^2-5z^2=4\). Its positive \(s\) are the even-index Lucas numbers \(L_{2r}\), since the positive norm-one units \((s+z\sqrt5)/2\) in the golden-ratio ring are the powers of \((3+\sqrt5)/2\). An elementary verification is to divide by a power until the unit lies in \([1,(3+\sqrt5)/2)\); its integer trace is at least 2 and strictly below 3, so it equals 1 as a unit. The odd-factor lemma with \(c=1\) now forces \(2r\) to be a power of 2 whenever \(s>1\) is a prime power: otherwise take an odd prime divisor \(q\) and use \(x=L_{2r/q}\ge3\). Finally \(L_2\equiv3,\ L_4\equiv7,\ L_8\equiv2\bmod9\), and doubling the index sends the residue \(u\) to \(u^2-2\), so all subsequent powers-of-two indices stay at 2. But \(s^3=p^h\equiv19\bmod27\) forces \(s\equiv7\bmod9\). Therefore \(s=7\), \(L=343\), \(N=13=I_1+I_2\), completing the list.

## Replay

The finite controls scan actual integer sums up to 200,000 and test their relevant prime-power transform. The Pell proof, not this cutoff, shows there are no further cases.

```js
function pp(n){
 if(n<2)return false;
 let p=2;while(p*p<=n&&n%p)p++;
 if(p*p>n)return true;
 while(n%p===0)n/=p;
 return n===1;
}
function test(f, norm, X=200000){
 const values=[];for(let n=0;f(n)<=X;n++)values.push(f(n));
 const out=new Set;
 for(let i=0;i<values.length;i++)for(let j=i;j<values.length;j++){
  const n=values[i]+values[j];if(n>X)break;
  if(pp(norm(n)))out.add(n);
 }
 return [...out].sort((x,y)=>x-y);
}
const O=test(n=>n*(2*n*n+1)/3,n=>n);
const I=test(n=>n*(5*n*n-5*n+2)/2,n=>27*n-8);
if(String(O)!=="2,7,19,25,2401"||String(I)!=="1,13")throw {O,I};
console.log({O,I});
```
