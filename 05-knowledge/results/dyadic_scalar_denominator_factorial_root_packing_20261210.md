# Factorial root packing bounds denominator-limited dyadic probes

December 10, 2026. Sharpens [Shannon's denominator-valuation bound](https://github.com/eliottcassidy2000/math/commit/88ac2ceb4b1e5bb84c4b21ea2036f42940f067bc). Take one unknown integer label from a known interval of \(Q=2^J\) consecutive integers. A probe is an integer-valued polynomial \(P\) whose coefficients have denominator 2-adic valuation at most \(t\), read via the scalar Fourier output at \(P(w)\bmod Q\). If \(J\ge t+4\), the number of predetermined probes needed to identify the label is at least
\[
 \left\lceil\frac{Q}{8N_t}\right\rceil,\qquad
 N_t=\max\{n\ge1:v_2((n-1)!)\le t\}.
\]
In particular the effective root capacity grows like \(t+O(\log(t+2))\), not \(2^t\). At \(t=2\) the optimum is still \(Q/32\) for \(Q\ge128\), by the earlier half-integral construction. At \(t=3\) the sharper lower bound is \(\lceil Q/40\rceil\); a single probe can separate exactly twenty antipodal pairs, but we do not claim a full decoder meeting this covering bound.

## From every separating pair to an actual low-derivative root

Choose a common denominator \(D\) with \(v_2(D)=t\) and \(F=DP\in\mathbf Z[w]\). Write \(R=2^{J-3}\), so an antipodal move has size \(4R\) up to sign. If a pair with endpoint \(x\) is separated, the same Taylor/phase argument as in the original bound gives
\[
 \ell=v_2(F'(x))\le t,\qquad v_2(F(x))\ge J-3+\ell.
\]
For completeness, the first-order increment of \(P(x)\) has valuation \(J-1-t+\ell\), and the remaining terms vanish mod \(Q\). A smaller conductor change does not distinguish an argument whose unit stays fixed mod 8; this gives the second inequality, and an increment divisible by \(Q\) gives no change at all. Because \(J-3>\ell\), Hensel gives an actual root \(\alpha\in\mathbf Z_2\) with \(v_2(x-\alpha)\ge J-3\) and \(v_2(F'(\alpha))=\ell\). One can verify directly by substituting \(X=x+2^{J-3}Y\) and dividing \(F\) by \(2^{J-3+\ell}\): the resulting polynomial modulo 2 is an affine map with unit slope, so its root lifts uniquely. Distinct roots with derivative valuation at most \(t\) cannot lie in the same residue mod \(R\), since their common root factors would force either derivative to have valuation at least \(J-3>t\).

## Root packing in the binary trie

For distinct roots \(\alpha_1,\ldots,\alpha_n\) in \(\mathbf Z_2\), divide successively by their monic linear factors. For every selected root,
\[
 v_2(F'(\alpha_i))\ \ge\ \sum_{j\ne i}v_2(\alpha_i-\alpha_j).
\]
The minimum possible value of the **maximum** on the right over sets of \(n\) roots is \(v_2((n-1)!)\). At depth one in the binary trie, the larger parity branch has size \(s\ge\lceil n/2\rceil\). A leaf in that branch pays \(s-1\) from its first common digit, plus the same problem for its suffixes. Recursing along larger branches forces at least
\[
 \sum_{j\ge1}(\lceil n/2^j\rceil-1)
   =\sum_{j\ge1}\lfloor(n-1)/2^j\rfloor=v_2((n-1)!).
\]
Consecutive roots \(0,\ldots,n-1\) attain it: the sum at root \(i\) is \(v_2(i!(n-1-i)!)\), never larger than the stated maximum and equal at \(i=0\). Hence \(n\le N_t\). A root residue class mod \(R\) contains at most four antipodal pairs. Cover all \(Q/2\) pairs to obtain the global lower bound. This argument applies to any polynomial degree.

## Exact phase price per root, and the twenty-pair bound

In fact a low-derivative root \(\alpha\) separates **four** pairs in its residue class mod \(R\) when \(t-\ell\) is even, and **two** when it is odd. Set \(e=t-\ell\) and \(c=(x-\alpha)/R\), read modulo 8. The paired values of \(c\) differ by 4. Since \(J-3>\ell\), Taylor about the root gives the exact probe-argument valuation \(v_2(x-\alpha)-e\); Taylor along the antipodal move gives increment valuation \(J-1-e\).
* For odd \(c\), the conductor exponent is \(3+e\), and the odd unit moves by 4 mod 8. At an odd conductor exponent this flips the phase; at an even exponent the phase uses only mod 4 and is unchanged. Thus these two pairs are separated exactly when \(e\) is even.
* For \(c=2\) versus 6, the conductor exponent is \(2+e\) and the odd unit moves by an odd multiple of 2. Both types of phase detect that change.
* For \(c=0\) versus 4, the argument valuations give different effective conductors (one may have argument 0 or a Fourier zero), hence distinct outputs.

This is an exact weighted packing formula: sum these four-or-two capacities over all low-derivative roots. For \(t=3\), at most six such roots exist. If there are six, they must split \(3+3\) by parity; if five, \(3+2\). A parity branch of size at least four is impossible, since it already costs \(3+v_2(3!)=4\). In a branch with three roots, the mod-4 split must be \(2+1\); a \(3+0\) split would cost too much. The pair has mutual distance valuation exactly 2, or else their derivatives exceed the budget. Their root product contributes derivative valuation 3 at the pair and 2 at the singleton. Write \(F\) as the product of all selected root factors times an integral polynomial \(G\). The pair forces \(G\) to be odd on its parity branch, so \(G\) is odd at the singleton as well. Thus the branch gives exactly \(4+4+2=10\) pairs. A branch of two costs at most eight pairs; four or fewer roots anywhere cost at most sixteen. Hence any one probe separates at most twenty.

The cap is attained for \(J\ge7\) by \(P(w)=\prod_{i=0}^5(w-i)/8\), an integer-valued polynomial. Its derivative valuations after multiplying by 8 are \(3,3,2,2,3,3\) at its consecutive roots, so the capacities are \(4,4,2,2,4,4\). Exact modular checks at \(Q=128,256,512,1024\) give precisely these six residue-class counts. Maximum single-probe coverage and the existence of an optimal all-label decoder are separate questions.
