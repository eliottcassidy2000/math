# Fermat offset sieve: square-root interval bound and marked octal rails

Let \(r\ge1\), \(M=2^{2^{r-1}}\), \(N=M^2+1=F_r\), and \(D(h)=2Mh-h^2+1=N-(h-M)^2\). For \(r\ge2\) we also have \(M=S^2\) with \(S\) a power of two. We prove an **absolute \(O(\sqrt H)\)** bound on the number of possible offsets in any interval of length \(H\ge2\), using only square tests at odd primes \(p\ll\sqrt H\) not dividing \(N\). This improves the \(O(H/\log H)\) bound from forbidding the two neighbor residues separately. The result is uniform in the rung and even in the position of the interval. It is a sieve of necessary conditions, not an existence or a second-orientation theorem.

## The centered odd table counts the entire conic

At an odd prime use the folded diagonal of the multiplication table, with \((h-M)^2\) and \(b^2\) on two copies of that diagonal. The sum condition is \(x^2+b^2=N\), with the centered address \(x=h-M\). Folding by \(x\mapsto-x\) or \(b\mapsto-b\) is a table compression, not permission to choose unrelated signs at different primes when reconstructing a bounded integer. This is the same distinction as in the archive's [one-eighth wedge and cubic Collatz coordinate](https://github.com/eliottcassidy2000/math/blob/ece52dd8c238062f08b988af5fc8d2e3277ce0da/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md).

For \(p\nmid N\), write \(\chi\) for the quadratic character, extended by zero. The conic has \(p-\chi(-1)\) points: \(y^2=x^2-N\) has \(p-1\) points by the bijection \((x-y)(x+y)=N\), giving \(\sum_x\chi(x^2-N)=-1\). Exactly \(1+\chi(N)\) conic points have \(b=0\), and all other admissible \(x\)'s have two lifts \(b,-b\). Thus the number of admissible offset classes is exactly
\[
\nu_p=\frac{p-\chi(-1)+1+\chi(N)}2\le \frac{p+3}{2}.
\]
For \(p\mid N\) on these Fermat rungs, \(-1=M^2\bmod p\), so every offset passes mod \(p\); discard these primes rather than claiming a half-table bound there.

At each good prime, the prime-power refinement off a zero of \(D\) is unambiguous once a square-root sign is marked. If \(D(h)\ne0\), let \(v=v_p(D(h))\). A root modulo \(p^a\) with \(a>v\) exists exactly when \(v\) is even and \(p^{-v}D(h)\) is a square unit mod \(p\). The roots are then the two unit branches lifted by Hensel after removing \(p^{v/2}\), each with \(p^{v/2}\) free final residues in \(b\bmod p^a\). When \(D(h)=0\bmod p^a\), precisely the multiples of \(p^{\lceil a/2\rceil}\) are roots. At \(p^k\parallel h\) with \(k>0\) we recover \(v_p(b-\delta)=k\) for exactly one \(\delta\in\{1,-1\}\), since \(D(h)-1=h(2M-h)\) and \(p\nmid 2M\). At \(p^k\mid h-1,h+1\) respectively, the marked quotient \(b/S\) is a root of \(2,-2\bmod p^k\); hence the allowed prime types \(1,7\) and \(1,3\bmod8\) respectively. They are restrictions on each prime, not a single Jacobi read.

## The missed primes cost a bounded amount on every rung

Put \(Q\ge3\). A prime \(p\mid N\) has \(\operatorname{ord}_p(2)=2^r\): \(2^{2^{r-1}}=-1\bmod p\) and the order divides \(2^r\). Therefore \(p\ge 2^r+1\). Using the distinct prime divisors only,
\[
\sum_{p\mid N}\frac{\log p}{p}\le
\frac{\log N}{2^r+1}<\log 2 .
\]
This is where knowing the Fermat order matters. No primality assumption or distribution theorem for Fermat factors is used.

Let \(L\) offsets in the chosen interval pass the odd square tests through \(Q\) at all primes not dividing \(N\). At each such prime, Cauchy–Schwarz gives at least \(L^2/\nu_p-L\) ordered distinct same-residue pairs. Each pair contributes at most \(\log H\) after weighting its prime divisors by \(\log p\). Consequently, for \(L>0\),
\[
 L\left(\sum_{3\le p\le Q,\ p\nmid N}\frac{\log p}{\nu_p}-\log H\right)
 \le \sum_{p\le Q}\log p .
\]
This is the pair-count proof of [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve). By \(\nu_p\le(p+3)/2\), the usual \(\sum_{p\le Q}(\log p)/p=\log Q+O(1)\), and the bounded loss just proved, the sum on the left is at least \(2\log Q-C\) for an absolute \(C\). The replacement of \(2/p\) by \(2/(p+3)\) costs at most \(6\sum_{j\ge2}\log j/j^2\). Take \(Q=c\sqrt H\) with one absolute \(c\) large enough to make the parenthesis at least one. The elementary Chebyshev bound on the sum on the right gives \(L=O(\sqrt H)\). Unlike the neighbor-only sieve, this proof uses a half-table constraint at essentially every testing prime. Neither the argument nor its result says the survivor bound is sharp.

## The two octal reads share a character, not a Bott return

On the signed Collatz table label \(m=4u+\epsilon\), \(\epsilon\in\{1,-1\}\), the first branch is a halving exactly when \((2/m)=+1\), interpreted as the supplementary character on odd \(m\). The rail sign is \((-1/m)\). The upper entry \(x=3u+\epsilon\) then gives \(u/2=(x-\epsilon)/6\); hence the \(1,7\bmod8\) **table labels** select respectively \((x-1)/6,(x+1)/6\), not division of the label itself. The same character \((2/p)\) selects the splitting support of \(h-1\). The support of \(h+1\) instead selects their product \((-2/p)\). These are the two distinct projections of the same two sign bits; equality of characters is not a correspondence between an offset and a Collatz orbit.

The dyadic square test adds genuinely deeper marks. With \(J=v_2(2M)\ge3\), even \(h\) survives over \(\mathbf Z_2\) iff \(h=0\bmod4\). For odd \(h\), write \(h=\epsilon+2^d u\), \(\epsilon\in\{\pm1\}\) chosen so that \(d\ge2\) and \(u\) is odd. Away from the deep boundary (\(d+4\le J\)),
\[
 v_2D=d+1,\qquad D/2^{d+1}\equiv-\epsilon u-2^{d-1}u^2\pmod8.
\]
So \(d\) must be odd; at \(d=3\) one needs \(u\equiv3\epsilon\bmod8\), and at odd \(d\ge5\) one needs \(u\equiv-\epsilon\bmod8\). At the boundary use \(D\) directly. In particular \(h=1\) gives \(D=2S^2\) when \(r\ge2\), a 2-adic nonsquare regardless of the odd-table tests (the generic neighbor filter on \(h-1=0\) is outside its nonzero-neighbor scope). For \(r\ge4\), \(h=25,41\) are both \(1\bmod8\) and have \(d=3\); the first is a local 2-adic square and the second is not. A fixed mod-eight class does not even decide the local square test. This is the loss-of-mark lesson in the archive's [marked Bott/Collatz calculation](https://github.com/eliottcassidy2000/math/blob/ece52dd8c238062f08b988af5fc8d2e3277ce0da/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md). [Atiyah–Bott–Shapiro](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) supplies actual Clifford stabilization in a different category; no eight-step arithmetic return or transfer of KO-classes is being used.

## Controls and open step

The exact mod-\(p\) count was replayed for each odd prime below 180 and every \(M\bmod p\), i.e. 3,264 cases. The first composite Fermat rung \(F_5=4294967297\) has the noncanonical normalized pair \(M-h=62264,\ b=20449\), so \(M=65536,\ h=3272\). Its neighbors illustrate the sign distinction: \(3271\) is prime and \(7\bmod8\), while \(3273=3\cdot1091\) with both primes \(3\bmod8\). The centered reconstruction shows a second orientation there because actual bounded integer legs were supplied, not because of the square tests. The square-root interval bound is a uniform way to limit the candidate addresses before any such reconstruction. The next missing step is a lower bound or construction of a noncanonical bounded point on the particular rung under investigation; a count of possible addresses cannot supply it.
