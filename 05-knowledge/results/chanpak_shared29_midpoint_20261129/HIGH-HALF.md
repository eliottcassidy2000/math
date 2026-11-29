# Reading the entire low half of a flat 161–163 word from its high half

**PROVED.** For the flat one-arc seed of midpoint \(H=162\) and root data \((e,U,G)=(23,299,59)\), specifying the high half of an address leaves only a bounded number of low halves to check against a prescribed target. This provides an unrestricted exact inverse in \(O(\sqrt T\,\mathrm{polylog}\,T)\) bit operations for this seed, where \(T\) is the target midpoint. At the exponent-61 perfect number the checks below cover every low half for two families of high halves. The nearest midpoint in the bounded-run family is **11,053,409,014 above** the target. Its two physical arc orientations differ by exactly two.

## Autocorrelation and the inverse

Use the [flat register and reciprocal-word conventions](reciprocal.py). A word is a positive \(n\)-bit integer \(x\) read from least to most significant bit, with 1 for the root contact \(K\) and 0 for \(P\). Extra high zero bits leave the height unchanged. If \(a_j=\operatorname{popcount}(x\mathbin{\&}(x\mathbin{\gg} j))\), write
\[
 Q=a_1+\sum_{j=1}^{n-1} 2^{j-1}a_j,\qquad
 H(x)=H-e(x\bmod2)+Ux-GQ.
\]
To obtain the formula, before step \(i\) the split register is \(2^iU-G\sum_{j<i}2^{i-1-j}x_j\), and after any noninitial step the preceding end register is \(G x_{i-1}\). Summing the increments \(x_i(u_i-e_i)\) proves the identity. Since \(0\le Q\le x\) (equivalently each step lies between the corresponding contribution \((U-G)2^i\) and \(U2^i\), with the initial end cost less than \(G\)), a target can occur only at widths \(n=\log_2 T+O(1)\).

Set \(r=\operatorname{rev}_n(x)\), and \(R=a_0-a_1\), the number of runs of ones. The crucial error bound is
\[
 0<\Delta=xr/2^n-Q\le 3R/4 .
\]
Indeed the product expansion gives \(\Delta=R-\tfrac12\sum_{j\ge1}2^{-j}(a_0-a_j)\), with \(a_j=0\) for \(j\ge n\). Every one-run loses at most \(j\) positions when shifted through \(j\) places, so \(a_0-a_j\le jR\), strictly for large \(j\). The lower bound follows from \(\sum_{j\ge1}j2^{-j}=2\). The term \(j=1\) gives the upper bound.

Split \(x=sv+y\) with \(s=2^k, k=\lfloor n/2\rfloor\). The high portion \(v\) has \(n-k\) digits. Let \(z=\operatorname{rev}_k(y)\) and \(r_v=\operatorname{rev}_{n-k}(v)\), so \(r=2^{n-k}z+r_v\). For a successful address with absolute midpoint error at most \(B\), set \(D=T-H\) and obtain
\[
 \frac{Us-(D+e+B)/v}{G}-1
 < z
 \le \frac{Us-(D-B)/(v+1)}{G}
       +\frac{3\lceil n/2\rceil}{4v}.
\]
This follows by solving \(H(x)-H+e(x\bmod2)=x(U-Gr/2^n)+G\Delta\) for \(z\), using \(sv\le x<s(v+1)\) and \(0\le r_v/2^{n-k}<1\). Use this with \(D-B>0\), as in the exact inverse and both computations below. When \(B=0\), the number of candidates is \(O(1+D/(Gv^2)+n/v)=O(1)\), since \(v\ge2^{n-k-1}\). Clamp to \(0\le z<s\), reverse its digits and evaluate the true midpoint. There are \(O(\sqrt T)\) possible high halves. The constants depend only on the seed. This inverse also works with any fixed flat seed satisfying the same recurrence and \(U>G>0,\ 0\le e\le G\).

## Exponent 61

**FINITE-EXACT.** Only widths 113 and 114 survive. In both widths the fixed high portion is 57 bits. For each family the remaining 56 or 57 chronological low bits were unrestricted. The runs in this table are runs of equal bits, counted only within the high portion. The Farey family consists of all \(v=\lfloor 2^{57}a/b\rfloor\) with \(1/2\le a/b<1\), in lowest terms, \(b\le16384\). Distinct such fractions give different high portions by Farey separation.

| Width | High portion family | Number of high portions | Nearest signed midpoint error | Address |
|---:|---|---:|---:|---:|
| 113 | At most eight runs | 268,602,259 | +15,882,751,148 | 10303464093308625331229252424444813 |
| 114 | At most eight runs | 268,602,259 | +11,053,409,014 | 10708161532777689551445354705069115 |
| 113 | Farey up to 16,384 | 40,799,669 | −344,473,599,710 | 9007749097962757008515098477286152 |
| 114 | Farey up to 16,384 | 40,799,669 | +1,076,192,517,830 | 10559621222553276952782651205041971 |

The run family covers \(268602259(2^{56}+2^{57})\) canonical words. None hits the prescribed integer exactly. Each pass begins with an error bound \(2^{56}\), shrinks it whenever a nearer witness is found, and retains every possible improvement by the displayed inequality. Actual evaluations use precomputed 16-step integer transformations. The code first tests direct one-step evaluations and inverses exhaustively through width twelve. The two families overlap and their address counts should not be added.

Compile and run from this directory.

~~~
c++ -O3 -std=c++17 high_half.cpp -o /tmp/chanpak-high-half
/tmp/chanpak-high-half 8
/tmp/chanpak-high-half 16384 farey
~~~

## Unrestricted decisions at smaller perfect numbers

**FINITE-EXACT.** Running the same inverse on *every* high half gives the least possible absolute midpoint error over all finite P/K words of this seed. The signs below are actual midpoint minus requested perfect number.

| Mersenne exponent | Nearest signed error | Witness address |
|---:|---:|---:|
| 5 | −58 | 1 |
| 7 | +52 | 28 |
| 13 | +204 | 122550 |
| 17 | +118 | 33979923 |
| 19 | +12 | 548890443 |
| 31 | +58 | 9561267388780383 |

At exponent 31 both widths 53 and 54 contribute all \(2^{26}\) high halves each. The nearer solution of width 53 is 724 below the perfect number. To reproduce all six complete decisions use `/tmp/chanpak-high-half 31 full` and substitute each of the other five exponents. The initial tolerance is \(\min(65536,\lfloor T/4\rfloor)\). Every tabulated absolute error lies below it. The width bounds include every competitor inside it. Words with no K leave height 162 and do not improve any entry.
