# Prime-prefix separation counts distinct sevenfold pairs and protected bridges

There are two different notions of width: the number of available input words, and the number of distinct exact integer outputs. This note proves that each of the [paired septuple family](../chanpak_prime_atoms_paired_septuples_20261202/README.md) and [protected +2 family](../chanpak_modular_complete_protected_bridge_20261202/README.md) supplies at least \(\gg_M X^{2/3}/\log X\) **distinct heights** up to \(X\) in every odd-compatible residue modulo any fixed \(M\), for all sufficiently large \(X\). The first result counts exact pairs \((H,7H)\), not prime values of \(H\).

## Product decoding

Both families have \(H(U)=37+\alpha U+\beta F(U)+\gamma(U\bmod2)\), with \((\alpha,\beta,\gamma)=(27,11,1),(71,23,23)\). Take \(B=2^b\), a prime prefix \(A\), a zero spacer with length \(\log_2 L\), and a final \(b\)-bit suffix \(w\); thus \(U=ALB+w\). Write \(r\) for the \(b\)-bit reversal of \(w\). Using \(L\) a power of two greater than one,
\[
 F(AL)=F(A)+(L-1)A+(A\bmod2),\qquad
 F(ALB+w)=F(AL)+F(w)+AL(B-1-r).
\]
There is no adjacent boundary correction at the last seam because \(AL\) is even. This gives \(H=L A K+E\), where
\[
 K=(\alpha+\beta)B-\beta r,\qquad
 E=37+\beta(F(A)-A+(A\bmod2))+\alpha w+\beta F(w)+\gamma(w\bmod2).
\]
Use the following parameters, bounding \(E\) by \(0\le F(v)\le v\):
\[
\begin{array}{c|c|c|c|c}
 & A & L & \text{offset }dB & \text{height band}/(LB^2)\\
\text{septuple}&(40B,56B)&1024B&640B&(1000,2300)\\
+2&(96B,128B)&4096B&3000B&(6000,13000).
\end{array}
\]
In both cases \(0\le E+dB<L\). Hence \(\lfloor(H+dB)/L\rfloor=AK\). The prime \(A\) is larger than every allowed \(K\), so it is the unique prime factor in its own prefix range. This recovers \(K\), then \(r\), then \(w\). The height bands for different widths are disjoint, since \(LB^2\) grows by a factor of eight when \(B\) doubles. Consequently an exact inverse for this subclass finds the width, tries only prefix primes in its known interval (trial division of the decoded product costs at most \(O(X^{1/3})\) candidate integers), reconstructs \(U\), and tests the exact height and desired motif.

## Spend a fixed suffix budget on the residue

Reserve the [fixed-width correction bank](../chanpak_fixed_width_from_below_20261202/README.md) in the last \(\ell_M\) bits of the suffix, including the four-bit protected motif for the +2 family. The proof works unchanged for both formulas since \(\gcd(\alpha,\beta)=1\); in the two choices of digit blocks the residue increment is multiplied by \(\beta\), with slots reserved accordingly. For each prime prefix the first \(b-\ell_M\) suffix bits are still free. There are \(\gg B/\log B\) prime prefixes by the prime number theorem in a fixed-ratio interval. The inverse distinguishes all these choices, giving \(\gg_M B^2/\log B\) starts. Select the largest dyadic \(B\) whose upper band fits below \(X\) (below \(X-2\) if capping both +2 endpoints, or below \(X/7\) if capping both sevenfold endpoints). Then \(B\asymp X^{1/3}\).

Example: \(A=1301,\ B=32,\ L=32768,\ w=5\) gives \(U=1,364,197,381\), prime \(H=42,460,634,129\) and exact septuple \(297,224,438,903\). The replay verifies this primality by trial division, 50,112 exact product checks without collisions, and all compatible residues through modulus 24. Taking \(M=14\) and residue 1 for the first height restricts the septuples to have exactly one factor 7.

## A target between residues and cofiniteness

Assume all odd primes other than 7 are realized, and use the explicit 49, 63 and 343 witnesses. Let \(T\) be the primes other than \(2,3,7\) with realized septuple. Every missing odd integer is \(7m\) with \(m\) odd, coprime to 7, not divisible by 9, and not divisible by any \(p\in T\). For a finite \(T_0\subset T\), counting by inclusion–exclusion gives at most
\[
 \frac{8X}{147}\prod_{p\in T_0}(1-1/p)+O(2^{|T_0|})
\]
missing odds up to \(X\). Thus \(\sum_{p\in T}1/p=\infty\) would imply density one **among the odds**, still short of cofiniteness. Neither the prime-prefix count (which counts exact integers, not prime outputs) nor the finite prime certificates proves this divergence.
