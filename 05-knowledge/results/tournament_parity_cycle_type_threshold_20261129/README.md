# Parity-changing tournament symmetries by cycle type

**PROVED.** This extends the [attachment recursion and the 24-bit model](../tournament_24bit_overlap_and_pfaffian_recursion_20261129/README.md) to all-order symmetry counts. For actual random switching classes, the quadratic sampling threshold for finding a parity exchange is \(1/4\) when converse is permitted. With relabeling alone the threshold depends on the 2-part \(L\) of the order: \(1/2-1/(2L)\). In particular it rises to \(1/2\) along powers of two.

## Fixed signatures without enumerating tournaments

A labeled switching class is encoded by \(\binom{n-1}{2}\) independent rooted signs. For a permutation with cycle lengths \(a_1,\ldots,a_c\), set
\[
 O=\sum_i\lfloor a_i/2\rfloor+\sum_{i<j}\gcd(a_i,a_j).
\]
This is the number of orbits on unordered pairs: each internal orbit is a cyclic distance, and between two cycles the orbits all have size \(\operatorname{lcm}(a_i,a_j)\). For \(\epsilon=1\) apply converse as well, and for \(\epsilon=0\) do not. The number \(F_\epsilon\) of fixed signatures is:

| Type | Conditions | Fixed signatures |
|---|---|---:|
| Ordinary | All lengths odd | \(2^{O-c+1}\) |
| Ordinary | All lengths even and with common 2-adic valuation | \(2^{O-c}\) |
| With converse | No fixed points; all lengths even with common 2-adic valuation | \(2^{O-c}\) |
| With converse | One or two fixed points; all remaining lengths \(2\bmod4\) | \(2^{O-c+1}\) |
| Otherwise | | 0 |

The ordinary case is the [Babai–Cameron cycle rule](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38). To derive both, let \(p_i\) be the parity of negative switching signs on cycle \(i\). The signed arc transport is \(a_{\pi u,\pi v}=(-1)^\epsilon d_ud_va_{uv}\). Across cycles of lengths \(a,b\), iterating along a pair orbit with length \(\ell=\operatorname{lcm}(a,b)\) makes the condition
\[
 (\ell/a)p_a+(\ell/b)p_b=\epsilon\ell\pmod2 .
\]
An antipodal pair in an even cycle of length \(a\) returns with its endpoints reversed, yielding \(p_a=1+\epsilon a/2\). A nonantipodal internal orbit forces \(\epsilon a=0\bmod2\); hence with converse no odd cycle has length greater than one. Two fixed points must have opposite parities when \(\epsilon=1\), so three fixed points are impossible. If a fixed point and an even cycle occur together, the even cycle must have \(p_a=0\), hence length \(2\bmod4\). For unequal 2-adic valuations on two even cycles the cross constraint sets the parity of the cycle of larger valuation to zero, contradicting its antipodal condition. The remaining allowed cases have one parity vector, except all-odd ordinary or the allowed fixed-point converse cases, which have two. For each parity vector there are \(2^{n-c}\) choices of vertex signs; each pair orbit gives one free starting orientation. Divide by \(2^n\), the number of ways to represent a fixed switching class and its sign lift.

## Is it an exchange of the two parity halves?

At even \(n\) the nonzero Pfaffian gives the parity character
\[
 \chi(\pi,\epsilon)=\operatorname{sgn}(\pi)(-1)^{\epsilon n/2}.
\]
A negative character gives an actual bijection of the two halves preserving every Hamiltonian path count. Its absence is not a proof the count multisets differ. A prescribed 22-cycle fixes 1,024 signatures either way but exchanges parity **only without** converse; a prescribed 24-cycle fixes 2,048 either way and exchanges parity both ways.

Weight each type by \(1/z_\lambda\), with \(z_\lambda=\prod_a a^{m_a}m_a!\). Sum the two fixed-point counts to get \(A,B\) separately and their character-weighted analogues \(A_\chi,B_\chi\). Then \(A\) is the number of classes up to relabeling, \(B\) the number of self-converse classes, and \((A+B)/2\) the number up to relabeling and converse. On each orbit, character averaging over its stabilizer gives 1 when all stabilizer characters are positive and 0 otherwise. So the number with ordinary exchange is \(A-A_\chi\), and with exchange allowing converse it is \((A+B-A_\chi-B_\chi)/2\) counted up to both operations.

| Order | Up to relabeling | Up to relabeling and converse | Ordinary exchange, up to relabeling | Exchange allowing converse, up to both |
|---:|---:|---:|---:|---:|
| 6 | 6 | 6 | 4 | 6 |
| 8 | 79 | 69 | 2 | 46 |
| 10 | 19,576 | 10,616 | 560 | 1,656 |
| 12 | 75,369,960 | 37,766,704 | 176 | 140,160 |

The replay independently checks 1,012 fixed-point calculations by elimination in rooted signs and then does the partition sums. For a power of two \(n\ge4\), the sole ordinary negative type is an \(n\)-cycle. Its contribution is \(2^{n/2}/n\) ordinary exchange classes.

## Borel–Cantelli and the ordinary-only stratification

Let \(n\) be even, \(D=\binom{n-1}{2}\) and \(L=2^{v_2(n)}\). For ordinary negative symmetry all allowed cycles are even, their number is odd, and their common valuation is \(v_2(n)\). Indeed each length divided by its common power of two is odd, so an odd number of them leaves an odd quotient of \(n\). Among these types the number of fixed signatures is maximized at all cycle lengths \(L\). To see this, split any cycle of length \(tL\) into \(t\) cycles of length \(L\). The internal-distance terms in \(O\) stay the same, the newly cross terms add \(L\binom t2\), and the old cross terms with any other cycle of length \(uL\) do not decrease because \(L\gcd(t,u)\le tL\). Subtracting \(c\) costs only \(t-1\); \(t\) is odd, so admissibility remains. This proves the exact maximum exponent
\[
 M_{\rm ord}=n(n-2)/(2L).
\]
For a uniform labeled signature write \(p_{\rm ord}\) for the probability of some ordinary exchange. One maximizing permutation and the union bound give
\[
 2^{M_{\rm ord}-D}\le p_{\rm ord}\le n!\,2^{M_{\rm ord}-D}.
\]

Allowing converse, the exact largest fixed-space exponent is \(M=n(n-2)/4\). Use two fixed vertices and \((n-2)/2\) transpositions for the lower bound. These indeed have negative \(\chi\). A negative reversing type with fixed vertices must have exactly two (as \(n\) is even); writing \(O_b,c_b\) for the even part, its exponent is \(O_b+c_b\). Splitting its even cycles into transpositions weakly increases \(O_b\) by the same cross-term argument and also increases \(c_b\). Without fixed vertices a negative reversing type must have common valuation at least two (valuation one makes the two character factors cancel). Splitting into cycles of that common 2-part bounds its exponent by \(n(n-2)/8\). Ordinary types satisfy the same overall bound \(M\). Thus, for the probability \(p\) of an exchange allowing converse,
\[
 2^{-(n-2)^2/4}\le p\le 2n!\,2^{-(n-2)^2/4}.
\]

Consequently a single infinite independent fair tournament has almost surely only finitely many even initial segments with a parity exchange. This only uses summability, not independence between segments. In batches of \(\lceil 2^{\alpha n^2}\rceil\) independent samples at each even order, the threshold is \(1/4\) allowing converse. Below it, successes are summable; at or above it, failures are summable since the expected number in a batch is at least \(2^{n-1}\) and independence bounds its failure probability by \(\exp(-2^{n-1})\).

For relabeling alone along any fixed stratum \(2^{v_2(n)}=L\), the threshold is \(1/2-1/(2L)\), including eventual success at equality: there the expected number is at least \(2^{(3/2-1/L)n-1}\). For fixed 2-parts \(L=2,4,8\), the respective thresholds are \(1/4,3/8,7/16\). Along powers of two, \(M_{\rm ord}=n/2-1\) and the threshold is \(1/2\). This is a genuine symmetry threshold, not the independent-packet model or a claim about elliptic-curve rank tails.

Run `python3 replay.py`.
