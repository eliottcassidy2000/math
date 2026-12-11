# A constructive CRT fringe obstruction improves the cluster-prime exponent

**Proved.** Let \(C(X)\) count [cluster primes in Elsholtz's sense](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers13clusteractarith.pdf). With \(C_2=\prod_{\ell>2}(1-(\ell-1)^{-2})\), over odd primes, one has
\[
 C(X)\ll_c X\exp[-c(\log\log X)^2]\qquad
           \text{for every }c<\frac{e^\gamma}{4C_2}=0.67448\ldots .
\]
The previous residue-capacity and nested-fringe route gave \(c<1/(4C_2)=0.37869\ldots\) with the same large sieve. The new input constructs a single missing difference if the fringe is too sparse. This is an upper bound, not a result on infinitude in Erdős #17.

## 1. Pick one composite witness per upper offset

For a cluster prime \(p\) and large \(t\), with \(p>t+2\log t\), let \(\mathcal A=\{p-q:p-t\le q\le p,\ q\text{ prime}\}\), and \(s=|\mathcal A|\). The differences \(p-b\) for every odd \(3\le b\le t\) require \(b-a\) prime for at least one \(a\in\mathcal A\): in the representation \(p-b=q-q'\), the lower prime is \(q'=b-a\). All upper offsets are even. Crucially, for each prime \(\ell\le\log t\) the offsets avoid one residue, namely \(p\bmod\ell\), because all upper primes are greater than \(\ell\).

Suppose \(s\le A\log t\) for a fixed \(A<e^\gamma/(2C_2)\), and put \(K=2e^{-\gamma}C_2\), \(\eta=1-KA>0\). For each odd prime \(\ell\le y=(\eta/4)\log t\), constrain \(b\) to the residue containing the most as-yet-unassigned offsets modulo \(\ell\), and assign that prime to all offsets captured. At most \(\ell-1\) classes hold offsets, so the remaining fraction at each step is at most \(1-1/(\ell-1)\). Mertens's product and the convergent twin-prime product give
\[
  s_{\mathrm{left}}\le s\prod_{3\le\ell\le y}
                         (1-1/(\ell-1))
       \le (1-\eta+o(1))\,\frac{\log t}{\log\log t}.
\]
The factor \(K\), including the omission of 2, follows from
\(1-1/(\ell-1)=(1-1/\ell)(1-(\ell-1)^{-2})\).
The prime number theorem supplies \((1-\eta/4+o(1))\log t/\log\log t\) distinct primes in \((y,\log t]\). Assign one different such prime to each leftover offset, and impose \(b\equiv a\) modulo its assigned prime. Impose \(b\) odd as well. All these choices are compatible by CRT.

The logarithm of the final modulus is at most the Chebyshev sum through \(y\), plus \(s_{\mathrm{left}}\log\log t+O(1)\). It is at most \((1-3\eta/4+o(1))\log t\), so there are \(\gg t^{\eta/2}\) choices of \(b\) in the required interval for large \(t\). For each offset at most one choice is bad because \(b-a\) equals its assigned prime. Avoid all \(s\) such exceptions. Then every \(b-a\) is either not positive or is divisible by a proper prime factor. This contradicts the cluster property. We have therefore proved the uniform fringe lower bound \(s>A\log t\) for every fixed \(A<e^\gamma/(2C_2)\), with \(t\) large and \(p>t+2\log t\). The prime number theorem here concerns only the small auxiliary primes, not the original fringe or any prime-pair correlation.

## 2. Keep the nested deadlines in the sieve

Take \(\mathcal H=\log\log X\), \(t_j=\lfloor\exp(j\mathcal H/J)\rfloor\), \(s_j=\lfloor A j\mathcal H/J\rfloor\), with \(J\) fixed and \(j=1,\ldots,J\). For \(p>2\sqrt X\) the fringe lower bound applies uniformly at all these deadlines. The increasing list of the first \(s_J\) offsets has its \(s_j\)-th member at most \(t_j\). Thus the log of the number of patterns is at most
\[
            \sum_j(s_j-s_{j-1})\log(t_j+1)
               =\bigl(A(J+1)/(2J)+o(1)\bigr)\mathcal H^2.
\]
This is the nested-fringe count in the recent discussion, now with the larger \(A\).

For a fixed pattern, apply [Montgomery–Vaughan's large sieve as stated by Elsholtz](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers13clusteractarith.pdf#page=2), with \(m=\lfloor s_J\mathcal H\rfloor\), \(Y=X^{1/(2m)}\), and only primes \(\ell\in(t_J,Y]\). Each such prime excludes all \(s_J\) residues, and they are distinct since \(\ell>t_J\); the large primality values \(p-a\) cannot equal \(\ell\). The elementary-symmetric denominator from the [residue-capacity proof](weil_erdos17_cluster_prime_residue_capacity_bound_20261211.md) retains \(m\)-fold products. Its log is at least \((A+o(1))\mathcal H^2\): the prime reciprocal sum is \((1+o(1))s_J\mathcal H\), and the collision probability for \(m\) independent sampled factors is \(O(\mathcal H^3/t_J)=o(1)\). Subtract the deadline entropy to get any exponent below \(A(J-1)/(2J)\). Choose the fixed \(A,J\) to obtain the announced bound, and absorb the negligible \(p\le2\sqrt X\).

## Finite CRT control

The upper prime \(p=1000000007\) has the following ten genuine prime offsets (no claim they exhaust a fringe): \(0,70,78,114,124,210,246,250,256,268\). Greedy choices modulo \(3,5,7,11\) respectively use residues \(0,0,2,3\), and cover them all. The odd choice \(b=2445\) illustrates the lower-compositeness check, including the need to exclude equality to an assigned prime. Every difference \(b-a\) is a proper multiple of a chosen small prime, despite the prime status of \(p-a\).

~~~js
const a=[0,70,78,114,124,210,246,250,256,268],p=1000000007,b=2445;
const checks=[[3,0],[5,0],[7,2],[11,3]];
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>=2;};
if(!a.every(u=>prime(p-u)&&checks.some(([q,r])=>u%q===r&&b%q===r&&b-u>q)))
 throw Error("CRT witness");
~~~
