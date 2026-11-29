# Reversal and run structure of a candidate at the exponent-61 midpoint

**PROVED.** For the permanent 161/163 flip let \(x\) encode the successive sink/root-contact decisions, first decision in the low bit. Its midpoint \(M(x)=162-23b_0+299x-59q(x)\) uses the autocorrelation polynomial of the [flat seed](ROOTED.md). Its only possible effective widths at the exponent-61 target are 113 and 114. Three exact inverses test different parts of this word space.

## A reciprocal product controls the endpoint error

For a word of width \(n\ge1\), write \(r\) for its reversal in exactly \(n\) bits, \(a_j\) for the number of pairs of ones at distance \(j\), and \(R\) for the number of runs of ones. The digit formula gives
\[
 D(x)=\frac{xr}{2^n}-q(x)=\frac{a_0}2+\sum_{j\ge1}\frac{a_j}{2^{j+1}}-a_1,
 \qquad 0<D(x)\le\frac{3R}4 .
\]
Indeed multiplying the word and its reversal pairs distances \(j\) and \(-j\). Within a single run of length \(L\) the right hand side is \(2^{-L}\), as follows by summing a finite geometric series. Between different runs all contributions are positive since their separation is at least two sites. For a given run, the total contribution with all later runs is bounded by pretending every site after the first separating zero is one. The geometric sum gives at most \((1-2^{-L})/2\). Adding the within-run term gives at most \(3/4\) per run. In particular, even a word of arbitrary complexity is within \(177R/4\) in midpoint of the simple expression \(162-23b_0+299x-59xr/2^n\).

If \(r=sx+c\) with \(s\in\{1,-1\}\) and assigned integer \(c\), the main term is a monotone quadratic in \(x\). On its physical interval its derivative is at least \(299-2\cdot59=181\). Invert it by an integer square root and inspect the bounded interval supplied by the error estimate. The congruence \(299x\equiv E-162+23b_0\pmod{59}\) gives the eligible addresses of each parity.

**FINITE-EXACT.** We tested every word in which at most four two-position mirror pairs fail to agree, or at most four fail to be complementary. The central bit in odd width is arbitrary. For agreement start with \(r-x=0\); a failed pair contributes one of the two signs of \(2^i-2^{n-1-i}\). For complementarity start with \(r+x=2^n-1\), correcting the central bit and adding signed \(2^i+2^{n-1-i}\) at failed pairs. These exhaust the specified differences. For width 113, the two tests consider respectively 6,104,673 and 12,209,346 signed offset assignments. At width 114 both consider 6,560,739 assignments. None gives \(E_{61}\). Membership of a putative address is checked by actual bit reversal and exact register evaluation.

## Prefixes with an arbitrary suffix

If a nonempty prefix ends at midpoint \(h\), split register \(u\), and \(0\le e\le g\), every remaining suffix with address \(y\) satisfies
\[
 (u-g)y\le E-h\le uy .
\]
For an actual nonempty prefix \(e=0\) or \(g=59\). Consequently \(uy=E-h\pmod{59}\). These bounds leave few or no candidate suffix integers when half the bits are known. Each survivor is evaluated literally by the rooted recurrence.

| Width | Prefix length | Prefixes in at most eight constant runs | Unrestricted suffix bits | Candidates passing interval and modulus | Exact hits |
|---:|---:|---:|---:|---:|---:|
| 113 | 56 | 471,529,984 | 57 | 1,602,479 | 0 |
| 114 | 57 | 537,204,518 | 57 | 516,581 | 0 |

The prefix count is \(2\sum_{k=0}^7{t-1\choose k}\) on \(t\) sites. Trailing zero bits give no additional midpoint. The disjoint search by widths covers every low half in the stated universe; there is a separate [high-half inverse](HIGH-HALF.md). These two searches overlap.

There is also a short factorization for terminal runs. From any prefix state \((h,e,u,g)\), a suffix \(P^b K^a\) with positive widths gives
\[
 E-h-g=(2^a-1)(u2^b-g).
\]
It follows either by summing the append rule or multiplying out. If \(a+b=L\) is known, \(S=h+2g+2^L u-E=u2^b+g2^a\). Since \(g\) is odd, one of \(a=v_2(S)\), \(b=v_2(S)-v_2(u)\), or \(2a=L+v_2(u)\) must hold. Trying all eligible integer widths decides the prefix exactly. A separate search through seven whole-word runs at both widths finds no witness. This last exclusion also follows from the unrestricted suffix result in the table.

Run these commands in this directory.

~~~sh
python3 -B reciprocal.py --defects 4
c++ -std=c++17 -O3 run_inverse.cpp -o /tmp/shared29-runs
/tmp/shared29-runs 7 check
/tmp/shared29-runs 7
/tmp/shared29-runs 8 half
~~~
