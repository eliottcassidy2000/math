# Full port blindness is a weighted square factorial

December 10, 2026. This sharpens [Euler's unit-square interpolation bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796946723182359) by using the nonunit ports too. It is an exact *degree-only* bound; it does not claim that tournament path-cover polynomials realize its extremizers. The method is the weighted square case of the [p-ordering/fixed-divisor framework](https://collaborate.princeton.edu/en/publications/generalized-factorials-and-fixed-divisors-over-subsets-of-a-dedek/).

Write the ordered port counts as \(P_k=k^s F(k^2)\), with \(F\in\mathbb Z[X]\) monic of degree \(r\) and \(s=n-2r>0\) (the Rédei–Berge cycle-defect grouping). For a prime \(p\), define \(W_j=W_j(p,s)\) by the following merge, starting with index \(j=0\). Take \(b=(p-1)/2,e=1\) for odd \(p\), and \(b=1,e=3\) for \(p=2\). The list \(W\) is the sorted multiset merge of:
\[
 \begin{array}{ll}
 b\ \text{copies of the list}& e m+v_p(m!)\quad(m=0,1,\ldots),\\[2pt]
 \text{one additional list}& s+2m+W_m\quad(m=0,1,\ldots).
 \end{array}
\]
This is an online recursion: the first entry is from a unit list, and at later stages the nonunit list index never exceeds the number of earlier nonunit choices, which is strictly below the output index. The first entry is zero.

**Theorem.** For every monic \(F\) of degree \(r\),
\[
 v_p\!\left(\gcd_{k\ge1} k^s F(k^2)\right)\le W_r(p,s),
\]
and the bound can be attained for all primes simultaneously among monic integer polynomials. With even nonnegative nonleading coefficients, it can still be attained simultaneously at all odd primes. In particular, for \(p=3,r=3,s=1\) the bound falls from Euler's unit-only value 4 to 2. For tournaments it gives the strongest bound that uses only \(r,s\), monicness and the indicated coefficient signs/parity, without cycle-realizability assumptions.

## Weighted Newton interpolation

Take the compact set of squares \(x=u^2\) in \(\mathbb Z_p\). At step \(j\) select \(x_j=u_j^2\) to minimize
\[
 s v_p(u)+\sum_{i<j}v_p(x-x_i).
\]
A fresh unit always gives finite cost; local minimizers can be used in \(\mathbb Z_p\). Integer port values are dense in this local domain, so they impose the same valuation lower bound. Let \(Q_j(X)=\prod_{i<j}(X-x_i)\) and let \(W_j\) be the minimum. If every \(k^sF(k^2)\) is divisible by \(p^t\), write \(F=\sum_{j\le r}c_jQ_j\) over \(\mathbb Z_p\). At \(x_j\), higher Newton terms vanish. Inductively each lower term already has weighted valuation \(\ge t\) at all squares, because \(v_p(c_i)\ge t-W_i\). Thus \(v_p(c_j)\ge t-W_j\). The leading coefficient \(c_r=1\) gives the bound. Conversely the monic \(Q_r\) attains the bound, since \(x_r\) witnesses the minimum. Reducing its coefficients modulo \(p^{W_r}\) gives integer models preserving the bound. Only finitely many primes have \(W_r>0\) (the unit branch has at least \(r+1\) zeros if \(p>2r+1\)). Apply CRT to the nonleading coefficients. The even-coefficient variant simply uses odd-prime congruences and separately imposes evenness: if \(W_r(2,s)>0\), parity of the local coefficient vector need not be all even, so the simultaneous assertion about even nonleading coefficients is **for odd primes**. Under that parity constraint, \(P_1=F(1)\) is odd and the port gcd has no factor 2, as in tournaments. Nonnegativity is achieved by adding multiples of the CRT modulus.

## Computing the two branches

Unit squares fill \(b\) disjoint cosets modulo \(p^e\), by Hensel for odd \(p\) or the usual lifting of odd squares modulo powers of two. Within one coset, selecting the points \(a+p^e m\) in order costs \(em+v_p(m!)\). Indeed the product of the first \(m\) translated consecutive integer factors has minimal valuation \(v_p(m!)\) on \(\mathbb Z_p\), by the integer-valued binomial polynomial with equality at \(m\). Distances between distinct cosets have valuation zero. In the nonunit branch, write \(u=pv\): each earlier nonunit node adds two to the common valuation of the difference, and the port weight adds \(s\). The remaining ordering problem is exactly the original one, on \(v^2\). Previous unit selections contribute zero there. This proves the recurrence without needing simultaneous orderings for different primes.

## The central factorial cases

For \(s=1\), \(W_r(p,1)=v_p((2r+1)!)\). For \(s=2\), \(W_r(p,2)=v_p((2r+2)!/2)\). Both are attained by \(F(X)=\prod_{j=1}^r(X-j^2)\) without the optional coefficient constraints. For the first identity use
\[
 kF(k^2)=(2r+1)!\binom{k+r}{2r+1}.
\]
The usual highest finite difference bounds the fixed divisor of any monic polynomial of degree \(2r+1\) by \((2r+1)!\). For the second, multiply by \(k\) and use \(k\binom{k+r}{2r+1}=(r+1)[\binom{k+r+1}{2r+2}+\binom{k+r}{2r+2}]\). For the matching upper bound, the highest centered finite difference of the even polynomial \(k^2F(k^2)\) is \((2r+2)!\); its symmetric positive and negative entries occur in equal pairs, and the zero entry vanishes. Half that factorial is therefore already an integral combination of its positive-port values. For general fixed \(s\), the \(s=1\) example still supplies the lower bound \(v_p((2r+1)!)\), and the ordinary finite difference supplies \(v_p((2r+s)!)\). Hence \(W_r(p,s)=2r/(p-1)+O_{p,s}(\log(2r))\). The recursion checked both central formulas for \(p=2,3,5,7\), \(r\le30\).
