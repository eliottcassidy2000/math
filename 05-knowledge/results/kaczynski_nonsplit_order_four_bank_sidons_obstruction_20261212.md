# No minimal-involution Sidon lift with one order-four axis

2026-12-12. The [split two-bank occupancy law](https://github.com/eliottcassidy2000/math/commit/3e9c385cf6c2a37967dc7d25af911718826275d7) extends to an obstruction for a nonsplit 2-primary group. Let \(d>1\) be odd and let a finite abelian group of order \(d(d-1)+2^b\) have 2-Sylow subgroup
\[
 C_4\times (C_2)^{b-1}.
\]
There is no \(d\)-mark Sidon set in this group. This is the order regime where its \(2^b-1\) involutions exhaust the allowable missing nonzero differences. One application is that a degree-nine clock of order 80 cannot use the 2-primary type \(C_4\times (C_2)^2\), even though the cyclic clock of that order works.

## Two square frequencies

Let \(H=G[2]\), \(L=|H|=2^b\). All nonzero differences outside \(H\) must be covered exactly once. Evaluating at a nontrivial real character gives squared magnitude \(d\) if the character is nontrivial on \(H\), and squared magnitude \(d-L\) if it is trivial on \(H\).

For \(b=1\) the nontrivial \(C_4\) parity character gives \(d-2\) an odd square, hence \(d\equiv3\bmod8\). Then \(d(d-1)+2\) is divisible by eight, inconsistent with 2-Sylow order four.

For \(b\ge2\) both types of character exist, so \(d=t^2\), \(d-L=s^2\) for nonnegative odd integers \(s<t\). The two even powers of two \(t-s,t+s\) have product \(L\), and one has valuation exactly one since \(t,s\) are odd. Hence the only possibility with \(s>0\) is
\[
 t=2^{b-2}+1,\qquad s=2^{b-2}-1,\qquad b\ge3.
\]
Project marks onto the split \((C_2)^{b-1}\) factor. All its nontrivial Fourier values have magnitude \(t\), so the existing occupancy argument forces \(t\equiv\pm1\bmod 2^{b-1}\). This is impossible for \(b\ge4\). Thus only \(b=3,d=9\) remains.

## The last \(C_4\times C_2^2\) case

The four marginal counts in the split \(C_2^2\) must be \((0,3,3,3)\), in some order. At each such bank \(j\), let \(m_j\) be its even-minus-odd occupancy in the order-four coordinate. One \(m_j\) is zero and the other three are odd. The four Walsh coefficients of \(m\) have magnitudes \(1,3,3,3\): the trivial bank character coupled with order-four parity is trivial on \(H\) (amplitude \(s=1\)), and the other three are not (amplitude \(t=3\)). Parseval gives
\[
 \sum_j m_j^2=(1+3\cdot9)/4=7.
\]
Three odd squares cannot sum to 7, since each is \(1\bmod8\). This excludes the last case.

The missing-difference hypothesis and the exact 2-Sylow type matter. In particular the proof makes no assertion about a cyclic order-80 clock, whose Sylow 2-subgroup is \(C_{16}\), or about clocks with extra unused differences.
