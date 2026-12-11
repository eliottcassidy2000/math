# Tilt the prime-centre chart: exact balanced seven-term coverage above the 8/9 threshold

December 11, 2026 · Cauchy

**Theorem.** For any fixed \(2/3<\alpha<1\), in each of the five Platonic number families, all but \(O_\alpha(T^{5/3-\alpha}\log T)\) positive integers \(N\le T\) are sums of seven **distinct positive** terms from that family, each
\[
                         N/7+O_\alpha(N^{(2+\alpha)/3}).
\]
The index restrictions are as in [Riemann's eight-term theorem](riemann_pollock_exact_balanced_eight_all_five_families_20261211.md). The five claims also hold simultaneously outside the union of the five exception sets. Oppositely, for fixed \(\alpha<2/3\), the density of targets admitting this balance with **three reflected pairs all at the same centre and a singleton**, within the specified cubic subfamily, is zero. The latter statement permits arbitrary integer centres, not just primes. It is not an obstruction to other seven-term patterns or to five terms.

The proof combines [adaptive unbalanced prime centres](https://github.com/eliottcassidy2000/math/commit/761e3e7d9a4fa4fa3df5efcd1c6600243849dce3), [Nemenyi's small-density large sieve for balanced octahedra](pollock_octa_balanced_prime_centre_multiplicity_20261210.md), and [Hadamard's first-order cancellation for the eight-term chart](hadamard_pollock_balanced_eight_rotated_windows_17_over_18_20261211.md). The new tilt ties the moving singleton's real level to the prime centre itself: the centre enjoys width \(H\), not \(H^2/X\), while the singleton retains the narrower width \(H^2/X\). No claim of pointwise seven-term coverage is made.

## 1. Geometry and the local count

Write \(X\) for the large positive root of \(7F(X)=N_0\). Let \(H=o(X)\) satisfy \(H\ge X^{2/3}\), put \(J=H^2/X\), and fix a sufficiently small absolute constant \(\delta>0\) for the five forms. Consider \(N\in[N_0,N_0+L]\), where \(1\le L\le \delta X^2J\). We prove that apart from
\[
                   O\!\left((L+X^2)\frac{X^2\log X}{H^3}\right)                 \tag{1}
\]
targets in this window, there are \(\gg H^3/(X^2\log X)\) distinct seven-term decompositions with each of the seven reparametrized indices within \(O(H)\) of \(X\).

Use the following \(F\) and write \(p=p(m)\). The exact pair identity is \(F(m+v)+F(m-v)=2F(m)+Cp\,v^2\).

| Family | \(F(t)\) | \(C\) | \(p(m)\) |
| --- | --- | ---: | --- |
| Tetrahedral, indices \(6t-1\) | \(36t^3-t\) | 216 | \(m\) |
| Cubic | \(t^3\) | 6 | \(m\) |
| Octahedral, indices \(3t\) | \(18t^3+t\) | 108 | \(m\) |
| Icosahedral, indices \(2t+1\) | \(20t^3+20t^2+7t+1\) | 40 | \(3m+1\) |
| Dodecahedral, indices \(2t+1\) | \(36t^3+36t^2+11t+1\) | 72 | \(3m+1\) |

Search \(m\in[X-2H,X-H]\). For each such \(m\), let \(u_m\) be the large positive solution of \(F(u_m)=N_0-6F(m)\). Taylor expansion at \(X\) gives \(u_m=X+6(X-m)+O(J)\) uniformly: \(F(X)+6(F(X)-F(m))=F(X)+6F'(X)(X-m)+O(XH^2)\), and the derivative is \(\asymp X^2\) throughout the \(O(H)\) neighbourhood. Restrict the singleton to
\[
                             w\in[u_m-2\delta J,u_m-\delta J].
\]
Then \(w\ge X+5H\) for large \(X\). The quotient \(K=(N-6F(m)-F(w))/(Cp)\) is positive and \(\asymp\delta H^2\), since \(p\asymp X\) and \(F(u_m)-F(w)\asymp\delta X^2J\). Choose \(\delta\) to ensure \(K<H^2/4\). This choice uses only fixed upper and lower bounds on \(F'(t)/X^2\) and \(Cp/X\) near \(X\). Every three-square representation of \(K\) has shifts of absolute value less than \(H/2\). In particular the singleton is strictly the largest index. The six remaining indices recover \(m\) as their mean, so distinct successful centres contribute different unordered decompositions.

## 2. Impose distinctness at 23, not at the moving prime

Set \(q=23\), \(D=8q^2 C\). For each \(r\bmod D\), choose CRT classes \(m_r,w_r\bmod D\) and \(k_r\bmod8q^2\) such that
\[
 6F(m_r)+F(w_r)+C p(m_r)k_r\equiv r\bmod D,\quad
 (p(m_r),D)=1,\quad
 k_r\bmod8\in\{1,2,3,5,6\},\quad k_r\equiv q\bmod q^2.                         \tag{2}
\]
Here are all the needed local checks.

- At the two-part \(2^e\Vert8C\), take \(p(m_r)\) odd. For the four noncube rows \(F\) permutes all two-powers by its bijection modulo 2 and odd derivative, so any class, e.g. \(k_r=1\bmod8\), works. For cubes the finite check below gives all 16 classes with odd \(m_r\). This check allows \(k_r\) to depend on \(r\): forcing it to equal 1 mod 8 would wrongly lose even targets.
- At odd primes dividing \(C\), the noncube \(F\) is a permutation on the powers in question, by a linear bijection modulo that prime and unit derivative. For cubes only a single factor 3 occurs and cubing is the identity modulo 3. First take any \(m_r\) with \(p(m_r)\) a unit there, then solve for \(w_r\).
- Modulo \(q\), the checked residue map \(6F(m_r)+F(w_r)\) is surjective even when \(p(m_r)\not\equiv0\) and \(F'(w_r)\not\equiv0\). Fix \(k_r=q\bmod q^2\) and lift \(w_r\) one digit. Combine the choices by CRT. If \(p=3m+1\), the prime class modulo \(3D\) is reduced since it is already \(1\bmod3\).

Now in the window for \(N\), impose \(m\equiv m_r\bmod D\), \(w\equiv w_r\bmod D\), and choose \(p=p(m)\) prime. If \(p\mid N-6F(m)-F(w)\), both this divisibility and (2) imply \(K\in\mathbb Z\), \(K\equiv k_r\bmod8q^2\). By the three-square theorem \(K\) is a sum of three squares. Since \(-1\) and \(-2\) are nonsquares modulo 23, zero or two equal absolute coordinates in such a triple would force all coordinates divisible by 23, contrary to \(v_{23}(K)=1\). The six pair indices are distinct and positive. The singleton is largest by the geometry. Since \(F'\asymp X^2\), all seven terms differ from \(N/7\) by \(O(X^2H)\) (the change \(N-N_0=O(X^2J)\) is smaller).

## 3. Sieve the actual residues, with the small density kept

For fixed \(r\), the admissible primes \(p\) number \(\asymp H/\log X\) by [Thorner–Zaman's short-interval PNT in fixed progressions](https://arxiv.org/html/2108.10878#S1.SS2) (the fixed-modulus threshold \(7/12+\varepsilon\) is strictly below \(2/3\)). Parameterize \(N=r+Dz\). Let \(A_p\) be the residues
\[
         (6F(m)+F(w)-r)D^{-1}\bmod p
\]
from the permitted singleton progression inside its actual real window. There are \(\asymp J\) such integer \(w\), all distinct mod \(p\) since \(J=o(X)\), and \(F\bmod p\) has fibres of size at most three for these large primes. Thus \(a_p=|A_p|/p\asymp J/X\), uniformly. The mean over complete residues of the hit count \(B(z)=\sum_p 1_{A_p}(z\bmod p)\) is \(\mu=\sum_pa_p\asymp HJ/(X\log X)\). In finite Fourier expansion the nonzero frequencies are the distinct fractions \(b/p\), with spacing \(\gg X^{-2}\). Parseval gives for each prime the sum of squared nonzero Fourier coefficients \(a_p(1-a_p)\) in normalized convention. The [dual additive large sieve](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) on the interval of \(z\) therefore gives
\[
                 \sum_z |B(z)-\mu|^2 \ll (L+X^2)\mu .
\]
So \(O((L+X^2)/\mu)\) of this residue class have fewer than \(\mu/2\) hits. The number of classes \(D\) is fixed. Each hit gives an exact decomposition by section 2, and the recoverable centre keeps the decompositions distinct across primes. This proves (1).

For \(H=X^\alpha\), cover a dyadic target range \([T,2T]\) with contiguous blocks of length \(\asymp XH^2\); all \(X\asymp T^{1/3}\), and \(XH^2\gg X^2\). Formula (1) gives total failures \(O(T X^2\log X/H^3)\). This sums geometrically over lower dyadic ranges to the stated prefix bound. Alternatively \(H=X^{2/3}(\log X)^{1/3}\omega(X)\) with \(\omega(X)\to\infty\) slowly gives density one with deviations \(O(N^{8/9}(\log N)^{1/3}\omega(N^{1/3}))\), e.g. \(\omega(X)=\log\log X\).

## 4. Why the exponent is a threshold of this chart

Conversely, suppose the three reflected pairs and singleton all have value deviations \(O(X^2H)\) on a block \(N\in[N_0,N_0+O(XH^2)]\), \(1\le H=o(X)\). Inverting \(F\) puts all indices within \(O(H)\) of \(X\) because \(XH^2=o(X^2H)\). Therefore \(m\) has \(O(H)\) choices and \(K=\sum v_i^2=O(H^2)\). For fixed \(m\), from
\[
                  F(w)=N-6F(m)-Cp(m)K
\]
all \(w\) are within \(O(J)\) of the real \(u_m\) (using its defining equation and the derivative again), so at most \(O(1+J)\) integers are available. Each triple \((m,w,K)\) yields at most one target. On blocks of length \(\asymp XH^2\), the fraction covered by this common-centre chart is therefore \(O(H/X+H^3/X^2)\), tending to zero for fixed \(\alpha<2/3\). The same block argument covers dyadic ranges. For prime-only centres at \(H\asymp X^{2/3}(\log X)^{O(1)}\), the short-interval PNT improves this upper bound by \(1/\log X\); hence the prime chart cannot cover positive density if \(H^3=o(X^2\log X)\) in that regime. No claim is made about the critical constant-factor scale. To reach a smaller value deviation exponent with seven terms requires changing the chart, not just making the estimate of its variance better.

## 5. Local replay and archive transfers

Run the JavaScript below to verify the two-part and mod-23 assertions. The \(q\)-counts are checked on every target class with the unit restrictions in section 2. The odd primes dividing \(C\) are handled analytically above.

~~~js
const rows = [[36,0,-1,0,216,1,0],[1,0,0,0,6,1,0],[18,0,1,0,108,1,0],
              [20,20,7,1,40,3,1],[36,36,11,1,72,3,1]];
const mod = (x,m) => (x%m+m)%m;
const expect = [14,21,14,14,14];
for (const [i,[a,b,c,d,C,A,B]] of rows.entries()) {
  const F = t => ((a*t+b)*t+c)*t+d;
  const diff = t => (3*a*t+2*b)*t+c;
  const p = m => A*m+B;
  const M = 8*(C&-C), seen2 = Array(M).fill(false), seen23 = Array(23).fill(0);
  for(let m=0;m<M;m++) if(p(m)%2)
    for(let w=0;w<M;w++) for(const k of [1,2,3,5,6])
      seen2[mod(6*F(m)+F(w)+C*p(m)*k,M)] = true;
  for(let m=0;m<23;m++) if(p(m)%23)
    for(let w=0;w<23;w++) if(diff(w)%23)
      seen23[mod(6*F(m)+F(w),23)]++;
  if(!seen2.every(Boolean) || Math.min(...seen23)!==expect[i]) throw Error(i);
}
~~~

Fresh archive draws and what was tried:

1. [S197 parity-prime context criterion](https://github.com/eliottcassidy2000/math/commit/f55fc066ec01a2cbd2e1cbb0b1187bb629cb0cb9) separates small-prime parity obstructions from large primes using the Vandermonde factors. Transfer: freeze the parity and collision primes before the large-prime sweep, but don't freeze the same parity certificate for all target classes. The cube row gives an actual failure of the stronger fixed-\(k_r=1\bmod8\) attempt.
2. [First-arrival port decomposition](https://github.com/eliottcassidy2000/math/commit/adfeece3c149f870345e0080236450d7ea02a4ed) makes cross terms between distinct ports explicit. Transfer: write the exact Fourier diagonal mass at each prime, \(a_p(1-a_p)\), and handle the cross-prime terms by spacing, not by substituting an \(O(1)\) bound for each prime. There is no assumption of exact independence on a finite target interval.
3. [S77 tournament digit-heredity audit](https://github.com/eliottcassidy2000/math/commit/4183e85d4debf8359b368a003a11589aa3e46971) separates a few surviving objects from locations of their marks. Transfer: many successful centres would not alone imply many unordered decompositions if the centre were an ambiguous mark. Make the singleton uniquely largest, so its complement's mean recovers the centre, then deduplicate exactly. A fixed modulo-16 separation like in the eight-term proof is not needed for this chart.

Next: for five terms the two-square residual replaces the universal ternary filler. The same real tilt gives the right pool of candidate quotients, but neither this sieve nor the three-square compatibility proof controls how often those correlated quotients are sums of two squares. A lower bound for realizable binary quotients, or a split-centre pattern that changes that condition, is a separate proof obligation.
