# Closing the negative-center Pollock deficit exponent in a subpower window

2026-12-11 · Cauchy. This combines [the negative-center exact lift](cauchy_pollock_negative_center_roth_lift_20261211.md) with [Hadamard's completed modular-circle sieve](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md). The latter proved every fixed deficit exponent below $2/3$. Here the deficit exponent **tends to $2/3$ in the same sequence of actual boxes**. It is still not a fixed-multiple endpoint or a pointwise Pollock theorem.

Put $g(Y)=\log Y/\log\log Y$, for large $Y$.

**Theorem.** In every sufficiently large odd-center bank box there are at least order $Y\exp(70g(Y))$ distinct targets with five distinct positive primitive tetrahedral indices, index sum $5m-q$, and
\[
 q=Y^{2/3-o(1)},\qquad q\ll Y^{2/3}e^{-100g(Y)}.
\]
Their diameter is $O(\sqrt{qY})$. There is also an **effective sequence of unbounded boxes** for which the same count holds and
\[
 Y^{2/3}e^{-140g(Y)} \le q\le Y^{2/3}e^{-120g(Y)} .
\]
The statements concern the same progression bank and integer five-term sums, not real or modular representations.

## 1. Keep the divisor factors in the completed norm count

Write $R_q(C)$ for the number of points on $x^2+z^2=C\bmod q$, with $q$ odd and $C$ a unit. Then $R_q(C)=q\prod_{p\mid q}(1-\chi_p(-1)/p)\ge q/\tau(q)$. In boxes with positive coordinates and two sides comparable to $H=\sqrt{qY}$, fix a primitive residue pair mod $M_0=12K$, coprime to $q$. The primitive norm count is
\[
 \frac{R_q(C)L_xL_z}{M_0^2q^2}
     \prod_{p\nmid M_0q}(1-p^{-2})
 +O_{M_0}\!\left(H q^{1/4}\tau(q)^2\log^3(2Hq)\right).
 \tag{1}
\]
This is the divisor-explicit form of Hadamard's estimate. To record the uniform factors, complete in both additive frequencies. The conic transform for nonzero frequency $(h,k)$ is bounded by
\[
 \sqrt q\,\tau(q)\sum_{d\mid(h,k,q)}\sqrt d .
\]
Indeed the two quadratic Gauss sums with unit auxiliary frequency square their quadratic signs; the surviving sum is a Kloosterman sum with first argument $-C$, a unit. Nonunit auxiliary frequencies reduce to the appropriate conductor and bring the indicated divisors. The [Weil–Salié composite-modulus bound, Iwaniec–Kowalski §11.7](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14) gives the factor $\sqrt q\,\tau(q)$. For frequencies divisible by $d$, the normalized nonzero interval coefficients have $\ell^1$ norm $O(\log(2q)/d)$. Excluding the simultaneous zero mode, this weights $\sqrt d$ by terms of order $d^{-2}$ and $d^{-1}$, so another factor $\tau(q)\log^2(2q)$ suffices, times $1+(L_x+L_z)/q$.

Insert this completion into the Möbius sum on common divisors through $S=\lfloor H/q^{1/4}\rfloor$. The intervals after division by $s$ have length $O(H/s)$, and their residue-step is a unit mod $q$ for all $(s,M_0q)=1$. The completion errors sum to $O((S+H\log(2H)/q)\sqrt q\,\tau(q)^2\log^2(2q))$. Rounding the interval lengths costs less. The tail of the divisor sum is $O(H^2/S)$ by counting positive multiples before arithmetic, and the omitted main-factor tail is smaller. This proves (1).

For later use, the elementary inequality
\[
 \tau(n)\le \exp\!\left(4\,\frac{\log n}{\log\log n}\right)
 \tag{2}
\]
holds for large $n$. For primes $p\le\sqrt{\log n}$, bound the logarithm of each exponent factor by $O(\log\log n)$; their total is $o(\log n/\log\log n)$. Above that cutoff use $e+1\le2^e$ and $\sum e\log p\le\log n$. In particular (1) is asymptotic to its positive main term whenever $q\ll Y^{2/3}e^{-100g(Y)}$: the relative error is
\[
 O\!\left(Y^{-1/2}q^{3/4}\tau(q)^3\log^3(2Y)\right)=o(1).
\]
We used the exact local positivity and a true unit conic, not a relative error for a possibly empty congruence class.

## 2. Choose denominators and count actual targets

Use the repaired primitive rational approximants $p/r$ from the negative-center proof: $p\equiv1,r\equiv24K\bmod240K$, $p/r-\sqrt[3]5\asymp r^{-2}$. Their denominators are comparable to the selected above-side convergent denominators and have logarithmic gaps of relative size $o(1)$ by Roth. For each large $Y$, choose one with
\[
 r\le Y^{1/3}e^{-100g(Y)},\qquad r=Y^{1/3-o(1)} .
\]
This is obtained by selecting a convergent below that cutoff divided by the fixed size-comparison constant in the residue repair. The step from one above-side denominator to the next is subpower, so the selected denominator has the stated logarithmic scale.

Write $c=5r-p$. The original exact phase condition fixes $t$ in a unit class modulo $576Kr$ and makes $D=[t^2(p^3-5r^3)+c]/(3r)$ satisfy the bank progression. Taking $D$ in the interior strip gives an interval of $t$ of length comparable to $Y^{1/3}$. The number of those $t$ coprime to $c$ is $\gg(Y^{1/3}/r)\varphi(c)/c$ with error $O(\tau(c))$; the ratio between the interval length and progression modulus is exponentially larger than both losses in (2). In particular there are $\gg(Y^{1/3}/r)e^{-4g(Y)}$ values. For each, $q=ct\asymp rY^{1/3}$ and the squared-radii congruence is a unit mod $q$ with primitive fixed residue mod $M_0$. Formula (1) gives $\gg Ye^{-4g(Y)}$ pairs. Every pair is an actual primitive positive five-term lift, as in the earlier proof. A target at fixed $t$ has at most $4\tau(x^2+z^2)\le \exp(9g(Y))$ pairs for large $Y$, because its square sum is $O(qY)$; distinct $t$ have distinct $D$. These estimates give at least order
\[
 Y^{4/3}r^{-1}e^{-30g(Y)}\ \ge\ Y e^{70g(Y)}
\]
targets. The intentionally loose constants absorb the fixed moduli and box constants.

For the effective subsequence, take the explicit repaired convergents with denominators $r$ in order and set $Y=\lceil r^3\exp(1200g(r))\rceil$. Then $\log(Y^{1/3}/r)=400g(r)=(400/3+o(1))g(Y)$. This satisfies the same margin and gives the two explicit bounds on $q$. That subsequence does not use a quantitative bound for Roth. The all-box lower scale is only logarithmic in the exponent; no fixed-multiple endpoint $q\asymp Y^{2/3}$ is claimed.

## Archive readouts

- [April quadratic Walsh eigenvalue calculation](https://github.com/eliottcassidy2000/math/commit/6e18264e19872a842f41f427bd356030c870b2c0): a transformed shell can preserve exact algebraic information while losing individual geometry. Here the completed conic shell controls errors, but the radii must still come from the same physical box.
- [July quadratic phase transport](https://github.com/eliottcassidy2000/math/commit/d6a7cb80cfec8db04879342b02a899fee4eb73ec): retain the unit phase after dividing by a common factor. Here the rescaled norm $C/s^2$ stays a unit, which controls all Kloosterman terms.
- [October conic-image audit](https://github.com/eliottcassidy2000/math/commit/6290b533134ca16342612489fefe27678bf368a7): an image with the right local geometry need not be the whole quotient. Here the positive CRT margin is checked explicitly and prevents replacing an endpoint limit by a fixed-multiple claim.

These are marked arithmetic reads of a two-pair tournament scaffold; the ordinary A000568 class retains neither the conductor nor the geometric box. Riemann's echo notch and Hadamard's history tomography offered analogous cases in which a normalized statistic loses the precision that determines an actual endpoint.

### Exact local replay

For each primitive frequency of a prime-power conductor in the replay, subtract the signed Kloosterman value as an integral polynomial in a primitive root. Exact vanishing means coefficients repeat in the cosets of the preceding conductor, which is equivalent to divisibility by the cyclotomic polynomial. No floating-point identity is assumed.

~~~js
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){for(let x=1;x<m;x++)if(mod(x*a,m)===1)return x;throw Error("not unit");}
let cases=0;
for(const [p,e] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2],[11,1]]){
 const q=p**e,period=q/p,sign=(p%4===1||e%2===0)?1:-1;
 for(let C=1;C<q;C++)if(C%p!==0){
  const pts=[];
  for(let x=0;x<q;x++)for(let z=0;z<q;z++)if(mod(x*x+z*z-C,q)===0)pts.push([x,z]);
  if(pts.length!==q-(p%4===1?1:-1)*q/p)throw Error("conic size");
  for(let h=0;h<q;h++)for(let k=0;k<q;k++)if((h%p!==0||k%p!==0)&&(h*11+k*7)%9===0){
   const D=Array(q).fill(0),K=mod(-(h*h+k*k)*inv(4,q),q);
   for(const [x,z] of pts)D[mod(h*x+k*z,q)]++;
   for(let t=1;t<q;t++)if(t%p)D[mod(-C*t+K*inv(t,q),q)]-=sign;
   for(let z=period;z<q;z++)if(D[z]!==D[z%period])throw Error("cyclotomic equality");
   cases++;
  }
 }
}
console.log({cases});
~~~
