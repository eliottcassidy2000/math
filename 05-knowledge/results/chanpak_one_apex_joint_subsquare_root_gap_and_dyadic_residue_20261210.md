# Couple a sub-square-root path-count gap to exact dyadic residue control

Euler's absolute one-apex gap and the [linear dyadic local law](tournament_one_apex_linear_dyadic_local_law_block_orthogonality_20261210.md) need not live on separate tournaments. The center constraint creates a palindrome. Its innermost pair controls the mod-4 class; its interior retains a two-adic local law for all the higher bits.

**Joint statement.** There is an absolute constant \(C\) such that for every sufficiently large real \(X\), every \(s\) with \(2\le s\le (\log_2 X)/40\) and every odd \(z\bmod 2^s\), a strong one-apex tournament on \(O(\log X)\) vertices has
\[
 H\equiv z\pmod{2^s},\qquad
 |H-X|\le C\left(X^{1/3}2^{5s}+2^{10s}\right).
\]
In the stated linear range of \(s\), the bound is \(O(X^{11/24})\), which is sub-square-root. Both odd mod-4 classes are available. This is not exact coverage of an integer target.

## 1. A center constraint creates a central palindrome

Let \(L=2^r\asymp X^{1/6}\). Use the one-apex binary word formed by \(U\) followed by the reversed complement of \(V\). The effective product is \(xy=(U+f(V))(V+f(U))\) with \(f\) the fractional reversed complement in each bit length, and the difference between \(H\) and \(xy\) is \(O(\log X)\) by the [exact weighted inversion error](chanpak_one_apex_exact_carry_center_difference_20261210.md).

* For equal bit lengths take \(S=U+V\equiv L-1\bmod L\). The low \(r\) bits of \(V\) are complements of those of \(U\). In the full spine the resulting two sets of \(r\) bits are mirrored copies, forming a central palindrome. The center satisfies \(x+y=S+1+O(L^{-1})\).
* For bit lengths \(m,m+1\) use \(S=2U+V\equiv L-1\bmod L\). The low bit of \(V\) is 1 and its next \(r-1\) low bits are the complements of the low \(r-1\) bits of \(U\). The same palindrome has an extra fixed central 0, with radius \(r-1\), and \(2x+y=S+1+O(L^{-1})\), by matching the complemented digits in \(2f(V)+f(U)\).

For the equal case choose \(S+1\) the least multiple of \(L\) at least \(2\sqrt X\), then choose \(U-V\) nearest the square-root target \(\sqrt{(S+1)^2-4X}\) in the required parity class. The unequal case uses \(\sqrt{8X}\), the target \(\sqrt{(S+1)^2-8X}\), and the congruence \(2U-V\equiv -S\bmod4\). The denominators in the resulting difference-of-squares formulas are 4 and 8, respectively. The difference is \(O(X^{1/4}\sqrt L)=O(X^{1/3})\); rounding has a bounded error. The centers for the two choices of the smaller factor are \(\sqrt X\) and \(\sqrt{X/2}\); their base-2 logarithms differ by \(1/2\). At least one is separated from integer logarithms by at least \(1/4\), so its two chosen leading integers fit the stated bit lengths with room to spare. The leading bits 1 of \(U,V\) give flags \(b_1=1,b_k=0\), hence the usual spanning directed cycle. This recovers a baseline \(H_0=X+O(X^{1/3})\).

## 2. Choose the mod-4 class at the innermost mirror pair

Reduce \(Q=(H-1)/2\) modulo 2. Only pairs of distances 1 and 2 matter, with unit coefficient for \(b_i(1-b_j)\). On expanding these terms modulo 2, each interior flag has two linear contributions, which cancel; the last two positions are irrelevant to the forthcoming flip. Toggle both copies of the innermost mirrored bit, keeping every other flag fixed. All affected quadratic monomials involving any third bit occur in mirror pairs, and these pairs cancel since the central neighborhood is palindromic. The sole unpaired quadratic term is the edge joining the two copies themselves: its distance is 1 in the equal case and 2 in the unequal case, and its value is \(w_0^2=w_0\). Thus this toggle changes \(Q\) by 1 modulo 2 and exchanges the two odd classes of \(H\bmod4\). It preserves the complementary-bit center relation and changes the integer difference by only \(O(1)\). Select the class of the requested \(z\) and pin the pair for the rest of the argument.

## 3. Fold the higher modular interactions inside the palindrome

Set \(Q=(H-1)/2\). Its pair interaction is \(c_d b_i(1-b_j)\) for \(j-i=d\), where \(c_1=1\) and \(c_d=2^{d-2}\) for \(d\ge2\). Work modulo \(2^{s-1}\) in \(Q\): distances greater than \(s\) vanish. Leave all flags pinned except mirrored pairs at a contiguous band of depths, starting at depth \(s+1\) from the center and ending at least \(s\) below the outer edge of the palindrome. This makes every relevant pair involving a free flag lie entirely within one half of the palindrome, with its mirror contribution in the other half. If the half-flags are denoted \(w_i\), the pair contributions combine to
\[
 c_d\big(w_i(1-w_j)+w_j(1-w_i)\big)=c_d(w_i+w_j-2w_iw_j).
\]
Each free site has both distance-\(d\) neighbors in its half for every \(1\le d\le s\). Thus after subtracting the baseline, the variable polynomial in \(Q\) has all coefficients even: the linear contribution at each distance is twice the corresponding \(c_d\), and the quadratic contribution visibly has factor 2. In particular \(H\) is unchanged mod 4 across this family. Dividing the change in \(Q\) by 2 leaves, modulo \(2^{s-2}\), exactly the original mixed coefficients \(-c_d\) on the one contiguous band, together with arbitrary linear terms from pinned bits. We can compute the division in the integers after discarding terms of degree or distance that are already 0 modulo \(2^{s-1}\); these terms disappear in the divided modulus.

The full-block Fourier path contraction applies to this divided polynomial with arbitrary linear terms. For completeness take \(m_0=\max(19,4s-5)\) free half-bits. For conductor \(2^t\), form \(b=\lfloor(m_0+1)/(t+1)\rfloor\) blocks of \(t\) bits separated by a pinned bit, conditioning on all remaining bits. Only adjacent blocks interact. Their kernels are normalized Fourier transforms with bit reversals, of operator norm \(2^{-t/2}\); phases within blocks are unitary multipliers. The conditioned coefficient is at most \(2^{-(b-1)t/2}\). For \(1\le t\le s-2\), we have \(b\ge4\), and \(b\ge5\) for \(t\le3\). The sum of nontrivial character bounds is therefore at most
\[
 \frac14+\frac18+\frac1{16}+\frac12\sum_{t=4}^\infty 2^{-t/2}<1.
\]
Pointwise Fourier inversion proves that every residue modulo \(2^{s-2}\) occurs for the divided change. Equivalently, every \(z\bmod2^s\) agreeing with \(b_X\bmod4\) occurs in this same family.

## 4. The real-height cost of exact residues

The free band and its margins need at most \(2s+m_0+O(1)=6s+O(1)\) levels of palindrome radius. Since \(r=(\log_2X)/6+O(1)\), this fits uniformly for \(s\le(\log_2X)/40\) once \(X\) is sufficiently large. The integer differences change by \(O(2^{s+m_0})=O(2^{5s})\) throughout these variants; the reversed fractions are bounded and add only \(O(1)\). The effective centers remain fixed within \(O(1/L)\). Their squared contribution to the product error is \(O(\sqrt X/L)=O(X^{1/3})\). The difference-squared contribution changes by \(O(X^{1/3}2^{5s}+2^{10s})\). The run-count and reverse-triangle offsets remain \(O(\log X)\). This gives the claimed simultaneous bounds while retaining the original spanning-cycle guards. The innermost pair and the deeper band handle the two binary scales separately without sacrificing the height bound.
