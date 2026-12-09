# Chan–Pak positivity: folded completion coefficients and a joint sevenfold mesh

**FINITE-EXACT:** \(R_n(h)>0\) for at least one \(n\le9\) for every odd \(23\le h\le2881\). The first miss across those orders is 2883; nothing here says it misses larger orders. A much smaller reflection cube certifies positive order-ten coefficients for individual targets absent below ten, including the prime \(2969\) and \(3269=7\cdot467\).

**PROVED:** for every modulus \(M\), every admissible residue \(r\), and every sufficiently large real \(X\), there are *paired strong completions* with counts \(H_-,7H_-\) and \(H_+,7H_+\), \(H_\pm\equiv r\bmod M\) and
\[
 H_-<X<H_+,\qquad |H_\pm-X|=O_M(X/\log\log X).
\]
“Admissible” means \(r\) odd if \(M\) is even; all residues are admissible if \(M\) is odd. This proves joint residue and real placement for the same witnesses, not an exact hit at \(X\). The all-target positivity demanded by [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) is still open.

## 1. Fold the fixed-ring count, not the packing inventory

Use the [fixed-ring absolute coefficient](../chanpak_ring_completion_character_20261209/README.md): \(R_n(h)\) counts chord orientations completing the directed spanning ring on \(\mathbb Z/n\mathbb Z\) and giving \(h\) Hamiltonian paths. Positivity is equivalent to a strong witness on that order, by Camion. Let \(B_n(h)\) count the completions fixed by reflecting labels \(i\mapsto1-i\) and reversing every arc. This reflection-converse is an involution preserving the pinned ring and \(h\).

For odd \(n\) ordinary fixed-point parity gives
\[
 R_n(h)\equiv B_n(h)\pmod 2.
\]
For even \(n\) let \(a=v_2(n)\). Rotation by the odd part of \(n\) generates a group \(P\) of order \(2^a\), acting freely on the completions at height \(h\): any rotational stabilizer acts freely on ordered spanning paths and has order dividing the odd integer \(h\). The reflection-converse acts on the \(P\)-orbits. A fixed orbit has exactly one reflection-converse from \(P J\) fixing each completion in it; two would give a forbidden nonidentity rotational stabilizer. Exactly half of \(P J\) are edge reflections, conjugate to \(J\); the other half fix two vertices and hence cannot fix any tournament (the arc between those vertices would have to be equal to its own reversal). Double-counting pairs of a completion and its fixing reflection-converse gives
\[
 \frac{R_n(h)}{2^a}\equiv\frac{B_n(h)}2\pmod 2 .
\]
In particular \(B_n(h)\) is even in this case. Counting all edge reflections in the full dihedral group also gives
\[
 R_n(h)\ge \frac{nB_n(h)}{2\gcd(n,h)}\qquad(n\text{ even}).
\]
Indeed each board can be counted by at most as many reflections as the order of its rotational stabilizer, which divides \(\gcd(n,h)\).

The pinned ring has \(d=n(n-3)/2\) free chords. A chord whose endpoints are swapped by \(J\) gives one free bit; the other chords occur in two-cycles sharing one bit with a specified sign. The number of free chords individually swapped is \((n-3)/2\) for odd \(n\), and \(n/2-2\) for even \(n\). The fixed cube therefore has dimension \((n+1)(n-3)/4\) or \(n(n-2)/4-1\), respectively. At order ten this is **19** freely chosen bits rather than **35**. This is a counting certificate and uses no selected tournament isomorphism representative.

### Exact receipts and a genuine limitation

The [C++ verifier](completion.cpp) computes the entire order-nine ring cube by the integer Walsh transform (134,217,728 completions, 1,482 distinct heights, minimum 75, maximum 3357). The directly computed order-nine fixed cube has 32,768 completions; its 590 odd height coefficients agree with the full cube modulo two. The fixed order-ten cube has 524,288 completions and 3,039 distinct heights; 1,544 have \(B_{10}(h)/2\) odd. [Replay](replay.py) checks the mass, the exact covered prefix, and the new minimum-order examples. On orders at most nine the entire union contains every odd 23–2881. Orders 3 and 4 have maximum 5 and do not enter this range.

| target \(h\) | \(B_{10}(h)\) | certified lower bound for \(R_{10}(h)\) | minimum ordinary and strong order |
|---:|---:|---:|---:|
| \(2969\), prime | 30 | 150 | 10 |
| \(3269=7\cdot467\) | 78 | 390 | 10 |

The prime and sevenfold-prime reductions prohibit any smaller decomposable witness for either example: a proper decomposition would need the unavailable factor 7, or contradict primality. The coefficient parity is not a necessary test. At 63 the only strong order is eight by the [earlier census and Busch cutoff](../chanpak_ring_completion_character_20261209/README.md), yet \(R_8(63)/8=2\) is even. Even summing the normalized first parity tests across all admissible strong orders can miss a target already realized. This removes “prove a universally nonzero folded parity bit” as a standalone proof strategy.

## 2. A physical sevenfold pair survives arbitrary ordered overlaps

Combine the [induced factor-seven seeds](../forty_two_7p_plane_20261116/INTERTWINER.md) with the [new four-state overlap transfer](../chanpak_overlap_transfer_two_switch_20261209.md). The coordinates needed at a shared apex are \(Z=H\) after removing it, the count \(H\) with it, and two signed sums \(F_+,F_-\) of paths starting in its out-neighborhood in the removal, weighted by the count on their complement. The sign is \(+1\) in \(F_+\) and \((-1)^{\rm number\ of\ vertices}\) in \(F_-\).

Take the larger row-mask board
\[
(256,269,281,97,299,327,407,319,8)
\]
with root 8 and take its induced board on subset mask 379, keeping root 8. Their states, in order \((Z,F_+,F_-,H)\), are
\[
(13,30,0,43),\qquad (91,210,0,301).
\]
These are the same seed tournaments as in the earlier near-sink lift; the conversion now verifies the states for the general signed overlap transfer. All four coordinates scale by exactly seven. Append any common finite sequence of nonempty ordered blocks sharing that root, with arbitrary internal tournaments and arbitrary root contacts. Between exclusive earlier and later blocks all arcs go forward. The four-state overlap recursion is homogeneous linear in the incoming state for each appended block, so it preserves sevenfold proportionality **for any sequence of such blocks**, not just the earlier transitive/singleton scripts. The induced relation persists as well. If the last block all beats the root, both outputs are strong: the root reaches all new vertices through the old strong nonroot core; every added vertex reaches the root either directly or through that final block. This turns the constructed counts into positive ring coefficients by Camion.

### Fix a residue without freezing the real scale

Call \(I=H-F_+\), \(F=F_+\), and start with \(I=13,F=30,Z=13,F_-=0\). The letters \(A\) and \(B\) each end with \(F_-=0\). Here \(A\) appends a singleton that beats the root, and \(B\) appends first a singleton beaten by the root and then one beating it. The transfer is
\[
 A(I,F)=(I,2F),\qquad B(I,F)=(I-F,4F+26).
\]
Write \(M=2^a m\) with \(m\) odd. Starting with \(v_2(F)=1\), for \(t=1,\ldots,a-1\) append \(A^{t-1}\) followed by \(B\) if bit \(t\) of \(I\) needs changing. This subtracts a number of valuation \(t\), preserves earlier bits, and restores \(v_2(F)=1\). Bit zero was already odd.

Modulo \(m>1\), both letters are permutations, so inverse letters can be interpreted as finite positive words. In composition convention rightmost first, \(T=B A^{-2}\) adds 26 to \(F\), and \((A T A^{-1})T^{-2}\) fixes \(F\) and adds \(3F/8-13\) to \(I\). Thus \(F\) can be placed anywhere modulo \(m\), with the sole constraint \(13\nmid F\) if \(13\mid m\): first multiply by a power of 2 to place \(F\bmod13\) (2 has order 12), then translate by 26. To tune \(I\), translate temporarily to an \(F\) for which \(3F/8-13\) is a unit mod \(m\), which is automatic mod 3 and at nonzero \(F\bmod13\), and avoids just one residue per other prime. After the \(I\) adjustment translate back. This is the algebra of the [earlier odd-part intertwiner](../forty_two_7p_plane_20261116/INTERTWINER.md), now used to protect a real-placement input state.

To make every positive letter in this modular word neutral for \(I\bmod2^a\), choose \(L\ge\max(1,a)\) a multiple of \({\rm ord}_m(2)\), or any such \(L\) when \(m=1\). Implement \(A\) by \(A^{L+1}\), and \(B\) by \(A^L\) *followed by* \(B\). The odd-part action is unchanged, and every \(B\) now subtracts a multiple of \(2^a\). Choose \(I+F\equiv r\bmod m\). Finally append \(A^L\), leaving the odd part fixed and giving \(F\equiv0\bmod 2^a\) and \(H=I+F\equiv r\bmod M\). This fixed, finite controller depends on \(M,r\), not on the real target.

## 3. Preserve the address along a genuinely two-scale mesh

If every vertex in an appended block \(U\) beats the root, write \(h=H(U)\), \(G=P_2(U)\), the count of ordered two-path covers allowing empty slots. Then with \(F_-=0\),
\[
 (I,F)\longmapsto(h I,G F),\qquad F_-'\!=0.
\]
Indeed \(L_\pm=d=0\), \(R_+=G-h\), and the overlap equations give \(H'=hH+(G-h)F\). For a singleton, \((h,G)=(1,2)\).

Use as the other block a transitive order \(\ell+2\) with only its first-last arc reversed, for an even \(\ell\ge4\). The unique common arc of all its directed cycles is the reversed one. Each odd cycle chooses an odd subset of \(\ell\) interior vertices in their increasing order. Thus the packing identities for \(H\) and \(P_2\) give
\[
 h=2^\ell+1,\qquad G=2^{\ell+2}+2(3^\ell-1).
\]
For \(P_2\), an odd cycle using \(k\) interior vertices contributes \(2^{\ell+2-k}\) above the empty-packing term; summing over odd \(k\) yields the displayed value. Since \(v_2(2(3^\ell-1))=3+v_2(\ell)<\ell+2\), \(G\) is not a power of 2. Choose \(\ell\) to be a multiple of \({\rm ord}_m(2)\) and of \({\rm ord}_{m'}(3)\) for the prime-to-3 part \(m'\) of \(m\) (order 1 for modulus 1). Then \(h\) is a unit modulo \(M\), \(G\) is a unit modulo \(m\): away from 3 they are congruent to 2 and 4 modulo every prime divisor of \(m\), and at 3 to 2 and 2.

Let \(e\) be a common multiple of the orders of \(h\) mod \(M\) and \(2,G\) mod \(m\). Appending \(ei\) singleton blocks and \(ej\) of the other block, in either order, produces the strong paired counts at the unchanged residue
\[
 N_{ij}=I\,h^{ej}+F\,2^{ei}G^{ej},\qquad 7N_{ij},\qquad i,j\ge0.
\]
A nonnegative number of final blocks suffices since the modular prefix already ended in a letter \(A\). We use \(F>0\); \(I\) may have either sign.

To obtain a uniform real bracket at \(X\), use \(0\le j\le J=\lfloor c\log X\rfloor\) for a sufficiently small positive constant \(c\) depending on the fixed modulus and blocks. Then \(G^{ej}\le X^{1/4}\) and \(|I|h^{ej}=O_M(X^{1/4})\). Modulo the logarithmic step of \(2^e\), the main term has phase \(j\alpha\), \(\alpha=\log_2 G\). This is irrational. More quantitatively, since \(G^q\ne2^p\) for any positive \(q\), for the nearest integer \(p\) to \(q\alpha\) the difference of two distinct integers and the mean-value theorem for log give \(\|q\alpha\|\ge c_1 G^{-q}\) with some absolute \(c_1>0\). Dirichlet approximation gives \(1\le q\le Q\), \(0<\delta=\|q\alpha\|\le1/Q\). The phases of \(j=rq\) for \(0\le r\le\lfloor1/\delta\rfloor\) have maximum gap at most \(\delta\) on the circle. Choosing \(Q=\lfloor(\log J)/(2\log G)\rfloor\) ensures these \(j\)'s are at most \(J\) for all sufficiently large \(X\), since \(QG^Q/c_1\le J\). Thus the phase gap is \(O_M(1/\log\log X)\). For phases just below and just above the target by slightly more than that gap, pick the dyadic exponent \(i\ge0\) on the corresponding turn of the circle. The small additive term is \(o(X/\log\log X)\); it cannot cross the reserved margins. This proves the displayed strict bracket and a strong order \(O_M(\log X)\). All constants are effective from the finite controller and elementary inequalities.

### Exact limitation of this two-scale strategy

For fixed \(M,r\) and its seed, the last construction gives only \(O_M((\log X)^2)\) distinct values through \(X\), since for large \(j\), \(F G^{ej}\) dominates \(|I|h^{ej}\). More generally any fixed finite alphabet of \(k\) blocks that all beat the root gives at most \(O((\log X)^k)\) heights from one fixed seed. Its diagonal transfers commute and the height depends only on \(k\) multiplicities; since \(G\ge2h\) (put a Hamiltonian path into either slot), the \(F\)-term dominates after enough blocks and each multiplicity is \(O(\log X)\). This is why using a denser selection of fixed multiplicative scales cannot give positive coefficients at every integer, even when it has both congruence and approximate placement. An exact route needs noncommuting contacts, new input states, or physical interval charts such as the [concurrent coprime widening criterion](https://github.com/eliottcassidy2000/math/commit/ace98e7b51).
