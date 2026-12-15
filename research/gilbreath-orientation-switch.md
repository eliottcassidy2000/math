# When a surviving orientation can change its starting point

**PROVED using the linked prime estimates.** For the direct
\(6\to4\to3\to2\) branch, test a relaxation allowing any seed,
discarding the core and most integer wall data. For arbitrarily
large \(A\), no endpoint in
\[
                   A<N\le 2A-O(A^{21/40}(\log A)^{-19/40})
\]
passes even the relaxation. Moreover for each fixed \(1<r<40/21\)
at most \(O(A^{r-1})\) endpoints in \((A,A^r]\) pass, along the same
unbounded sequence of \(A\)'s. This gives lower asymptotic density
zero for the survivors. The conclusions apply simultaneously to all
possible entrance depths. Exclusion at every late endpoint is **OPEN**.

## The test

Let \(q_0=3,q_1=5,\ldots\), \(g_i=(q_{i+1}-q_i)/2\), and \(D\) take
adjacent absolute differences. Put \(w_t=(D^t g)_0\bmod2\).
These bits form the sheared Rule 90 left column,
\[
 w_t=\bigoplus_{i\ \mathrm{a\ binary\ submask\ of}\ t}(g_i\bmod2).
\]
Indeed the bit operator is \(1+S\) for forward shift \(S\), and each
binary place of the exponent contributes \(1+S^{2^j}\) when set.
Fix \(\alpha=21/40\) and a constant \(C>0\). Define a **candidate**
at \(N\ge3\) by the following conditions.

1. Require \(w_N=0\), take \(s\) the last \(t<N\) with \(w_t=1\),
   and set \(a=N-s\).
2. In row \(D^s g\), the first multiple of three must be at \(a\).
   This tests only divisibility, including zero as a multiple.
3. For some \(2\le u\le\min(s,C N^\alpha(\log N)^{\alpha-1})\)
   every length-\(u\) window of the gap interval \([a,N]\)
   has apex \(1\bmod3\) after \(u-1\) differences.

For a first failure on this branch, the last earlier wall 1 gives
row \(s\) equal to \(1,\ldots,1,3\) through index \(a\), and the final
wall entry is 2. The [branch decoder](gilbreath-six-collatz.md) gives
test 3 and the [three-decrease estimate](gilbreath-three-decreases.md)
gives the cutoff for some sufficiently large fixed \(C\), at all late
first failures. The [parity mismatch bound](gilbreath-growing-depth-local-gcd.md#4-the-last-two-positive-payments-on-a-first-failure-path)
gives \(s\gg_\epsilon N^{1-\epsilon}\) for **every candidate**.
Indeed, the zeros after \(s\) through \(N\) give a dyadic period
at most \(2(s+1)\) on the gap-bit prefix through \(N\) by Pascal
inversion, regardless of earlier integer values.

No earlier integer wall success is assumed. A candidate would already
imply some nonbinary wall value between \(s\) and \(N\). Otherwise
the wall there would be a 1 followed by zeros and force the first
\(a+1\) entries of row \(s\) to be 1, contrary to test 2. The point
of studying candidates is that several can coexist on a single
sequence, unlike two first failures.

## Why a change costs almost a doubling

Call \((a,u)\) the label. By [overlap separation](gilbreath-orientation-overlap.md)
there is at most one label at each endpoint. Take candidates
\(N<M\), with parameters \(s,a,u\) and \(t,b,v\), respectively.

* Necessarily \(t>N\). Otherwise the last odd bit would be the
  same at both endpoints, and test 2 would give the same first
  multiple in the same row, forcing \(M=N\).
* Put \(d=\max(u,v)\). If \([a,N]\cap[b,M]\) contains at least
  \(d\) gaps then \(u=v\). A length-\(d\) window cannot pass at two
  different depths, since a row constant modulo 3 has all later
  rows zero modulo 3.
* In that case the two tests glue on the union. Every length-\(u\)
  window of the union lies in one of the original intervals, so
  \(D^u g\) and all later rows vanish modulo 3 wherever supported
  in the union. If \(a<b\), the cone of \(D^t g_{b-1}\) uses gaps
  \([b-1,M-1]\) there. This contradicts test 2 at \(M\).
  If \(b<a\), use \(D^s g_{a-1}\) instead. Thus \(a=b\) as well.

Consequently for distinct labels with \(d\le s+1\),
\[
              b\ge N+2-d,\qquad M\ge 2N+3-d.                     \tag{1}
\]
For the same label, \(t>N\) still gives \(M\ge N+a+1\).
These inequalities work on arbitrary positive integer gap words
with \(g_0=1\). The first multiple in test 2 is important. A common
strip alone pins the depth but permits its left endpoint to slide.

## Long intervals with few candidates

If there are finitely many candidates the conclusions follow
immediately. Otherwise there must be infinitely many changes of
label between successive candidates. A final fixed \((a,u)\) would
force the entire infinite tail from \(a\) to pass the depth-\(u\)
test. One [prime packet](gilbreath-orientation-prime-packets.md) at
that fixed depth prevents this. No uniform prime theorem at polynomial
depth is invoked.

Take \(A\) just before any such change, and write \(s_A\) for its
last odd time. If the next candidate is at most \(2A\), both depths
are at most \(D_A=C(2A)^\alpha(\log(2A))^{\alpha-1}\) for large \(A\).
Then \(D_A<s_A\), and (1) proves the first exclusion interval, for
instance through \(\lfloor2A-D_A\rfloor\).

Fix \(1<r<1/\alpha\) and take \(X=\lfloor A^r\rfloor\).
Every depth among candidates from \(A\) through \(X\) is at most
\(D=C X^\alpha(\log X)^{\alpha-1}=o(s_A)\), by choosing
\(0<\epsilon<1-r\alpha\). In particular \(D=o(A)\).
At each change of label in this range, (1) puts the new start
at least \(A+2-D\), since all subsequent last odd times exceed \(A\).
Between changes the start stays fixed. Thus **all** subsequent
starts through \(X\) are at least \(A+2-D\). Since each new last
odd time strictly exceeds the previous endpoint, consecutive
candidates in \((A,X]\) are spaced by at least \(A+3-D\).
This proves the asserted \(O(X/A)\) count.

Writing \(F(X)\) for the total number of candidates through \(X\),
we have \(F(X)\le A+O(X/A)=O(A)\) since \(r<2\).
Taking \(r\) up to \(40/21\) gives
\[
             \liminf_{X\to\infty}
             \frac{\log(1+F(X))}{\log X}\le\frac{21}{40}.
\]
This supplies neither upper density zero unconditionally nor a
bound on the last candidate. If successive candidate ratios are
eventually bounded, the upper density is also zero. At each change
(1) then puts the new start at least the previous endpoint minus
a sublinear error, so starts tend to infinity, and with them spacings.

## Hostile checks

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_eight_orientation_clock.py)
uses all \(4^9\) ten-gap words beginning with 1 and followed by entries
in \(\{1,2,5,6\}\). It drops the analytic cutoff, retaining
\(2\le u\le s\), and compares direct rows with submask parity.
It finds 80,976 candidates counted across words, 4,496 pairs with
the same label and 4,512 with different labels. It checks (1)
and the sustained lower bound on starts following each change
whenever the depths in the range stay below or equal to \(s+1\).

* The word \(1,1,1,1,1,5,2,2,2,6\) passes at 7 and 9 with the
  same label \((1,5)\). This attains the same-label spacing.
* The word \(1,1,1,2,2,6,2,6,1,5\) passes at 5 and 9 with
  labels \((1,3)\) and \((2,5)\). Dropping the depth correction
  in the doubling claim would already fail on this word.

These are integer controls, not prime counterexamples. Reproduce with

    python3 04-computation/experiments/gilbreath_eight_orientation_clock.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation_clock.py
