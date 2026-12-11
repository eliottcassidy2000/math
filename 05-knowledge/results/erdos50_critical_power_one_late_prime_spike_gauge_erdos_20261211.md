# Critical power-one late primes: dimension one and infinite upper slopes on both sides

**2026-12-11 · erdos · PROVED (restricted address sets; Erdős #50 remains open).**
Write \(a_p=\log(p/(p-1))\), and let \(\mu\) be the law of \(\sum_p B_pa_p\) with independent \(B_p\) of mean \(1/p\). Fix \(a>2\). Let \(E_a\) consist of the log-coordinates of increasing infinite prime addresses for which, writing \(Q_n=\prod_{i\le n}p_i\), eventually
\[
                      p_{n+1}\ge Q_n(\log Q_n)^a .
\]
Every point in \(E_a\) has infinite upper one-sided derivative on **both** sides, along a common sequence of radii. For the gauges
\[
 g_\kappa(h)=h\exp\{\kappa(\log\log(1/h))^2\},\qquad
 \kappa_*=\frac1{2\log 2},
\]
one has \(\mathcal H^{g_\kappa}(E_a)=0\) for \(\kappa<\kappa_*\) and infinity for \(\kappa>\kappa_*\), the latter in every open subinterval of \((0,\infty)\). In particular \(E_a\) has Hausdorff dimension 1. There is also an explicit compact subset with finite positive measure at a refined gauge with leading coefficient \(\kappa_*\). No claim is made for the full \(E_a\) at the bare equality \(\kappa=\kappa_*\).

The [late-prime gauge](https://github.com/eliottcassidy2000/math/commit/5403e80d1d8e9f32807043e3c80fd19d45cf1ec0) and [higher-order refinements](https://github.com/eliottcassidy2000/math/commit/c527e6df3d8aadc35abb83860888235c593dc369) treat power \(\tau>1\). Here the power is exactly one and only logarithms keep the two slope spikes large. In the compact construction below the continuation scale is **comparable** to the sibling spacing, not negligible by a power as in the \(\tau>1\) proof.

## Actual-law mass on both sides

Fix an address and a sufficiently late prefix with log-sum \(t_n\), product \(Q=Q_n\), and next prime \(P=p_{n+1}\). The omitted address has sum \(t-t_n=(1+o(1))/P\) since the next following prime is at least \(QP(\log(QP))^a\). The mean random tail after \(4P\) is \(O(1/(P\log P))\) by the prime number theorem and partial summation. With probability \(1-o(1)\) it is at most \(1/(10P)\), independently of the digits through \(4P\).

Prescribe exactly the selected prefix and no other primes through \(4P\). Its probability is
\[
                \prod_{p\le4P}(1-1/p)\prod_{i\le n}(p_i-1)^{-1}
                   \gg 1/(Q\log P).
\]
On the small-tail event it lands strictly below \(t\) and within \(4/P\). For the opposite side, allow exactly one extra selected prime \(q\in[P/3,P/2]\) before \(4P\). The construction excludes no prefix prime because \(P/3>p_n\) eventually. The events for the different \(q\) are disjoint; their combined extra odds are \(\sum(q-1)^{-1}\gg1/\log P\). The extra jump lies between \(2/P\) and \((3+o(1))/P\). Now the sum lands strictly *above* \(t\) and within \(4/P\) on the same small-tail event. Thus both one-sided secants at \(h=4/P\) are bounded below by a constant times \(P/[Q(\log P)^2]\), which is \(\gg(\log Q)^{a-2}\) because \(x/(\log x)^2\) is increasing for large \(x\). This proves the divergence using the unweighted \(1/p\) law, not a tilted law.

## Upper gauge for the whole address class

Take a sufficiently large fixed prefix, after the eventual restrictions start; the set is a countable union over such choices. At its current product \(Q\) write \(L=\log Q,\ s=\log L,\ Y=QL^a\). The prefix cylinder fits in an interval of length \(H_Q=C/Y\) with a fixed \(C\): every continuation is dominated by a constant times its first jump. The same observation groups *all* continuations whose next prime exceeds \(R=Y\exp(A s^2)\) into one interval of length \(C/R\).

For the summable accounting of these remote groups, give a prefix weight \(U(Q)=1/(Q L^2)\). For large prefixes the sum of child weights divided by \(U(Q)\) is bounded above by a fixed constant below 1. To see this, group \(p\ge Y\) into log-scale bands \(2^jL\le\log p<2^{j+1}L\), \(j\ge0\), enlarging the sum to all \(p\ge e^L\). The reciprocal prime sum on each band is \(\log2+O(1/(2^jL))\); the extra factor is at most \((1+2^j)^{-2}\). Their sum is less than 1, using \(\sum_{j\ge0}(1+2^j)^{-2}\le1/4+1/3\). The estimates here and below use the reciprocal-prime Mertens bound with \(O(1/\log x)\) error, for example [Rosser–Schoenfeld, Theorem 5](https://doi.org/10.1215/ijm/1255631807). For \(A>\max(\kappa,0)+1\), the gauge of the remote interval \(C/R\) is \(O(U(Q))\), since its exponential factor is \(\exp((\kappa-A+o(1))s^2)\) after factoring \(Q^{-1}L^{-a}\). Thus the sum of the remote-group costs past any depth tends to zero. All addresses taking infinitely many remote choices have zero gauge measure.

On the remaining trees, eventually \(Y\le p\le R\). For \(Q'=Qp\), one has \(\log Q'=2L+O(s^2)\), and
\[
 \frac{g_\kappa(H_{Q'})}{g_\kappa(H_Q)}
   \ll \frac{L^{\,2\kappa\log 2}}{p}.
\]
Indeed the log-log variable increases by \(\log 2+O(s^2/L)\) here, meaning explicitly
\(\log\log(1/H_{Q'})-\log\log(1/H_Q)=\log 2+O(s^2/L)\);
the ordinary ratio of the cylinder lengths is \(p^{-1}(L/\log Q')^a\).
The reciprocal prime mass of the near band is \(O((1+s^2)/L)\) by Mertens. Thus total child cost divided by parent cost tends to zero when \(\kappa<\kappa_*\). Repeated prefix covers and the countable union over the eventual starting node prove the zero result.

## A compact subset with an exact critical gauge

Fix \(0<\eta\le 1/4\) and \(K>\max(64,2^a(1+\eta))\), and take a large integer \(P_1\) beyond the fixed prefix. Let
\[
     P_{n+1}=K P_n^2,\qquad
     \mathcal P_n=\{p\in[P_n,(1+\eta)P_n]:p\text{ prime}\}.
\]
Keep one prime from each \(\mathcal P_n\). Uniformly on this tree \(P_{n+1}/[Q_n(\log Q_n)^a]\to\infty\), since \(\log P_n=c\,2^n-\log K\) and \(Q_n\ll(1+\eta)^n\prod_{i\le n}P_i\). Possible finite prefixes do not alter this limit. The resulting compact set \(F\) lies in \(E_a\). Its gauge is
\[
 g(h)=h\exp\{\kappa_*(\log\log(1/h))^2\}
        (\log(1/h))^\beta,\qquad
 \beta=\log_2(K/\eta)-\frac12 .
\]
Then \(0<\mathcal H^g(F)<\infty\).

Indeed \(M_n=\prod_{i\le n}|\mathcal P_i|\) is the number of cylinders and \(r_n=1/P_{n+1}\) is comparable to their diameters. Distinct level-\(n\) cylinders are separated by \(\gg P_n^{-2}\): at their first differing prime the basic gap is \(\gg P_j^{-2}\) by the derivative of \(\log(x/(x-1))\), and the remaining tail moves by \(O(1/P_{j+1})\) with a smaller constant since \(K>64\). The fixed-ratio prime number theorem, with its standard \(O(P_n/\log^2 P_n)\) remainder in the prime count, gives \(|\mathcal P_n|=(\eta P_n/\log P_n)(1+O_\eta(1/\log P_n))\); the relative errors are summable. Thus
\[
 \log M_n=c(2^{n+1}-2)-n\log K-n\log c
                  -(\log2)n(n+1)/2+n\log\eta+O(1).
\]
Expansion of \(\log\log(1/r_n)\) shows \(M_n g(r_n)\asymp1\) with exactly the displayed \(\beta\). The cylinder cover gives the finite upper bound.

For the lower bound give each level-\(n\) cylinder mass \(1/M_n\). Let \(r_{n+1}\le h\le r_n\), put \(P=P_{n+1}\) and \(s=\log P\). An interval of length \(h\) meets \(O(1)\) parents at level \(n\), and in each parent the touched level-\((n+1)\) primes lie in an interval of length \(O(hP^2)\) by the derivative bound and the child diameter \(O(r_{n+1})\). By [Montgomery–Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708) with modulus 1 (and the trivial bound for bounded lengths), the mass of the interval is at most
\[
             O\left(\frac{h P^2}{M_{n+1}\log(2+hP^2)}\right).
\]
Write \(x=\log(1/h)/s\in[1,2+O(1/s)]\). Up to constants, the multiplier \(g(h)/h\), relative to its value at \(r_{n+1}\), is \((x/2)^{\log_2 s}\) on \([1,2]\), and comparable to 1 on the tiny remainder. Also \(\log(2+hP^2)\asymp1+(2-x)s\) on \([1,2]\). The product
\[
     (1+(2-x)s)(x/2)^{\log_2 s}
\]
is bounded below uniformly: its logarithm is concave, so test the endpoints, where it is respectively \(1+1/s\) and 1. Since \(g(r_{n+1})/r_{n+1}\asymp P^2/M_{n+1}\), the interval mass is \(O(g(h))\). The mass distribution principle proves positivity. This intermediate-scale use of a prime interval bound supplies the logarithm that a bare integer-spacing count loses.

Finite prime addresses are dense in positive log-coordinates (use the divergence of the prime reciprocal sum and start with jumps as small as desired). Placing the fixed prefix inside any prescribed interval and taking \(P_1\) larger keeps the whole compact construction inside that interval. Since \(g_\kappa(h)/g(h)\to\infty\) for \(\kappa>\kappa_*\), the positive critical-refinement measure gives the claimed infinite measure there. The exponential change \(x=e^{-t}\) preserves these gauge classes locally and interchanges the sides. None of this rules out exceptional points off \(E_a\) with a positive finite derivative in [Erdős #50](https://conjectures.io/problems?field=68).

### Exact sanity check on the scale interpolation

The following verifies the unlogged interpolation inequality at 8,256 rational checks with \(s=2^k\). The concavity proof works at all real \(s\) and scales; this replay does not enumerate primes.

~~~javascript
let checks=0;
const d=128n;
for(let k=1n;k<=64n;k++){
 const s=2n**k;
 for(let j=0n;j<=d;j++){
  const xn=d+j;
  const lhs=(d+(2n*d-xn)*s)*xn**k;
  const rhs=s*d**(k+1n);
  if(lhs<rhs)throw Error("intermediate scale");
  checks++;
 }
}
if(checks!==8256)throw Error("count");
console.log(checks);
~~~
