# Erdős #49: a hybrid prime estimate lowers the mesoscopic threshold to 0.5558

**PROVED unconditionally for a range of widths. [Exact prime maximality](https://conjectures.io/problems/erdos49-erdos-49-variants-primes-maximal) remains OPEN.** There are absolute \(\eta,c>0\) such that along any prime-anchor path up to \(N\), the sum of widths of its positive edges satisfying
\[
        x^{2779/5000}\le y-x\le x^{2/3+\eta}
\]
is \(O(N^{1-c})\), where \(x\) is the left genuine prime anchor. The sum of the gains is at most the same bound. The right anchor may be a genuine prime or the terminal sentinel \(N+1\). The exponent \(2779/5000=0.5558\) is below \(17/30\), and below the \(7/12\) onset of the [previous mesoscopic argument](fermat_erdos49_mesoscopic_prime_anchor_power_saving_20261211.md). This is not a claim that a single qualifying edge has nonpositive gain.

The key is to treat the small cofactor intervals differently at the two ends of the divisor range: average the exceptional prime counts for the longer intervals, but use Brun–Titchmarsh for the remaining short intervals near the square-root divisor scale. An exact rational check keeps the combined density coefficient below one. The analytic input is [Gafni–Tao's power-saving exceptional-measure bound](https://arxiv.org/pdf/2505.24017#page=15), not simply an almost-everywhere PNT with an unspecified exceptional rate.

## 1. From the exceptional-measure theorem to an integrated error

Choose \(\theta=2/15+\Delta\), where \(\Delta>0\) is sufficiently small and \(\Delta\le3\cdot10^{-5}\). Gafni–Tao's calculation at the end of their Section 3 gives \(\mu(\theta)\le1-9\Delta/13\). Thus for any fixed discrepancy tolerance \(\xi>0\) there is a fixed \(\sigma>0\) for which the measure of \(t\asymp Q\) satisfying
\[
 |\psi(t+t^\theta)-\psi(t)-t^\theta|\ge \xi t^\theta
\]
is \(O_\xi(Q^{1-\sigma})\), on any fixed enlarged dyadic annulus. We use this direct result; the same paper flags a gap in an older claimed exceptional-set estimate for exponents below \(1/2\), so the proof here uses Gafni–Tao directly.

For a constant window length \(Q^{\theta+\varepsilon_0}\le H=o(Q)\), with fixed \(\varepsilon_0>0\), there is a nonnegative error \(E_{Q,H}\) such that
\[
 \left|\pi(t+H)-\pi(t)-\frac H{\log Q}\right|
 \le (2\xi+o(1))\frac H{\log Q}+E_{Q,H}(t),
 \qquad \int_{t\asymp Q}E_{Q,H}(t)\,dt\ll_\xi H Q^{1-\sigma}. \tag{1}
\]
Indeed integrate \(v^{-\theta}[\psi(v+v^\theta)-\psi(v)]\) over \([t-CQ^\theta,t+H]\) for an upper bound and \([t,t+H-CQ^\theta]\) for a lower bound, with \(C\) large enough for the annulus. A point \(n\asymp Q\) is counted over the starts \(v\) between the solution of \(v+v^\theta=n\) and \(n\); its full integral weight is \(1+O(Q^{\theta-1})\). In the lower interval no point outside \((t,t+H]\) is counted; the upper interval gives full weights to all points of it. Endpoint losses cost \(O(Q^\theta)\) in the integrated main term. Good starts have normalized count \(1+O(\xi)\); at bad starts it is \(O(\log Q)\) by the integer count. Dividing by \(\log Q\) and integrating the bad-start overlap in \(t\) gives the \(L^1\) estimate by Fubini. Prime powers other than primes have total prime weight \(O((1+H/\sqrt Q)(\log Q)^2)=o(H)\) by power spacing, uniformly. This proves (1).

## 2. Split the smaller prime into two analytic ranges

Work on \(x\in[X,2X]\). Bin the widths by \(W\le y-x<(1+\varepsilon)W\), with fixed small \(\varepsilon>0\). For \(t\in[x-\varepsilon W,x]\), every fitting composite lies in the enlarged interval \((t,t+(1+2\varepsilon)W]\). Its smallest prime factor exceeds \(X/(2W)\), since \(n-\varphi(n)\ge n/p\) and the rectangle forces defect at most the edge width. Thus at most three prime factors are possible for \(\eta\) sufficiently small. Write \(a=\log W/\log X\), and put \(b=48743/100000\).

For \(a\le3/5\), the three-factor branch is absent at large \(X\). For the semiprime branch \(n=pq\), \(p\le q\), set \(Q=X/p\), \(H_p=(1+2\varepsilon)W/p\).
- For \(p\le X^b\), one has \(H_p/Q^\theta\) at least a fixed power of \(X\), since \(2779/5000-b-\theta(1-b)>0\), with room for the \(O(1/\log X)\) width-bin rounding. Apply (1) in the \(q\) variable and sum over the primes \(p\). The \(L^1\) norm of the resulting error in \(t\) is
\[
 O\!\left(\sum_p pH_p(X/p)^{1-\sigma}\right)
 \ll W X^{1-\sigma/2},
\]
using \(p\ll\sqrt X\) and the bounded reciprocal sum over primes in the polynomial range \(p\ge X/(2W)\).
- For \(X^b<p\le \sqrt{3X}\), the interval in \(q\) has length \(\asymp W/p\gg X^{a-1/2}\). Use [Montgomery–Vaughan Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) with modulus 1, giving at most \(2H_p/\log H_p\) primes. There is no exceptional-set error from this part.

Partial summation of the prime number theorem over \(p\) gives the total upper density coefficient, in units of \(W/\log X\), at most \((1+O(\xi+\varepsilon)+o(1))G(a)\), where
\[
 G(a)=\int_{1-a}^{b}\frac{du}{u(1-u)}
       +2\int_b^{1/2}\frac{du}{u(a-u)}. \tag{2}
\]
The first denominator uses \(\log(X/p)\) and the second uses \(\log(W/p)\). Replacing multiplicative constants in the divisor endpoints by their log exponents changes the coefficient by \(o(1)\), uniformly in the indicated range. The two terms are convex on \([2779/5000,3/5]\): the first has derivative \(1/[a(1-a)]\), increasing for \(a>1/2\); the second has a convex kernel in \(a\). The exact upper endpoint sums below bound \(G(2779/5000)<0.998\) and \(G(3/5)<0.84\). Hence there is a fixed positive density gap on the entire band, which survives the \(o(1)\) bin rounding and sufficiently small fixed \(\xi,\varepsilon\).

For \(a\ge3/5\), (1) works for **all** \(p\le\sqrt{3X}\); the summed error is as above. The semiprime coefficient is now at most \((1+O(\xi+\varepsilon)+o(1))\log[a/(1-a)]\le\log2+O(\xi+\varepsilon+\eta)+o(1)\). If triprimes fit, \(W\gg X^{2/3}\); set \(U=\max(1,W/X^{2/3})\). For \(p\le q\le r\), the first two primes lie between \(c_1 X^{1/3}/U\) and \(C_1 X^{1/3}U\), and \(pq\ll X^{2/3}\). Brun–Titchmarsh or the integer bound for bounded lengths gives \(O(W/[pq(1+\log U)])\) choices of \(r\). The reciprocal-prime sum on the indicated \(p,q\) range is \(O((1+\log U)/\log X)\). Thus triprimes cost \(O(W(1+\log U)/\log^2X)\), with coefficient \(O(\eta)+o(1)\). Taking \(\eta,\varepsilon,\xi\) sufficiently small gives a fixed gap also on this second band.

## 3. Transport the gap to disjoint edge starts

For each \(t\in[x-\varepsilon W,x]\) the inner interval \((t+\varepsilon W,t+W]\) lies within the edge, apart from possible endpoints. By (1) with \(Q=X\), its prime count is at least \((1-O(\xi+\varepsilon)-o(1))W/\log X\) minus an error of integral \(O(WX^{1-\sigma})\) over \(t\). At most two endpoint primes need to be removed; the last sentinel edge is no different. Since a positive edge has more chosen composites than omitted primes, (2) and its upper-window counterpart imply that the sum of the nonnegative prime and cofactor errors is \(\gg W/\log X\) **at every such \(t\)**. Markov bounds the measure of these starts by \(O(X^{1-\sigma/2}\log X)\).

Within a width bin the start intervals \([x-\varepsilon W,x]\) are disjoint along one path, since each preceding edge in that bin has width at least \(W\). Their lengths are \(\varepsilon W\), comparable to the original widths. Sum the resulting width bound over the \(O_\varepsilon(\log X)\) bins and over dyadic annuli, and absorb the logs into a smaller \(c>0\). The terminal cap obeys the same proof because only \(x<n<y\), \(\varphi(n)\ge x\), and the number of primes strictly between the endpoints are used.

**Boundary.** The bound leaves an uncontrolled gap between the [power-thick square-root range](erdos49_anchor_power_saving_thick_sqrt_band_20261211.md) and \(0.5558\), and does not handle widths above \(x^{2/3+\eta}\). No prime maximality claim follows.

## Exact endpoint certificate

The first integrand in (2) decreases on its integration range; the second increases there. Sum 256 left rectangles for the first and 256 right rectangles for the second at each endpoint. Each rational rectangle is rounded upward individually at denominator \(10^9\); the two resulting numerators are 996,809,956 and 834,844,913. The exponent margin is verified in the same exact arithmetic.

~~~js
(function(){
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g];};
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const sub=([a,b],[c,d])=>q(a*d-b*c,b*d);
const mul=([a,b],[c,d])=>q(a*c,b*d);
const div=([a,b],[c,d])=>q(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>c*b;
const one=q(1),U=q(48743,100000),A=q(2779,5000),K=q(3,5),theta=add(q(2,15),q(3,100000)),N=256,scale=10n**9n;
if(!gt(sub(A,U),mul(theta,sub(one,U))))throw Error("exponent");
const up=([n,d])=>(n*scale+d-1n)/d;
function cap(a){
 let lo=sub(one,a),w=div(sub(U,lo),q(N)),v=0n;
 for(let i=0;i<N;i++){
  const z=add(lo,mul(q(i),w));
  v+=up(div(w,mul(z,sub(one,z))));
 }
 lo=U;w=div(sub(q(1,2),lo),q(N));
 for(let i=1;i<=N;i++){
  const z=add(lo,mul(q(i),w));
  v+=up(div(mul(q(2),w),mul(z,sub(a,z))));
 }
 return v;
}
const a=cap(A),b=cap(K);
if(a>=998000000n||b>=840000000n)throw Error("coefficient");
})();
~~~
