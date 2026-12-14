# A shared Pascal slot can require three pulses: 5,156 unavoidable odd tolls

The [borrow-aligned support certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md) counts each occupied high Newton slot once. Keep its entire low-phase word and one can charge the **minimum pulse multiplicity**, not just occupied support. The fixed Lucas-language veto has enough power on actual prime signs to improve 1,792 odd tolls to **5,156** in the newest 256-gap test, with the same source prefix and no independence assumption.

## Low-phase word within one high Newton slot

Use that certificate with \(P,M\) powers of two, \(0\le r<P\), and \(n\ge P(2M+1)+r\). A route feeding one of the newest \(r+1\) raw gaps and paying \(H\) odd siblings represents the marked prime sign array with at most \(H+r+1\) pulses. Before alignment each pulse is a submask indicator on \(n-e-i\) with \(1\le e\le r+1\). Write \(i=Pt+y,\ n=PQ+s\), and put \(z=(s-y)\bmod P\). Retain \(z=0\) or \(r+1\le z\le P-1\). This is exactly Hardy's two borrow groups. Ignore the \(z=0\) column for the new motif tests, but keep it for the original support bound.

After shearing the two groups, reversing the chosen aligned \(M\)-block, and applying Pascal in the high position, each pulse can contribute to only one high Newton coefficient index. At that index it gives either zero or a low Lucas word in the argument \(z-e\). Along \(r+1\le z\le P-1\) this is a consecutive ordinary interval inside \([0,P-1]\); no separate low wrap or borrow is present for that pulse. In the physical \(y\) ordering it is read backwards, and may split into two chunks with different row starts. The argument remains consecutive in \(z\). Thus a nonzero high coefficient needs one pulse, and its entire aligned low word can require more.

* A single Lucas word cannot contain both \(11\) and \(101\): an odd submask fixes parity of every one, while an even submask gives constant adjacent pairs in a fixed alignment. Both forbidden configurations can be witnessed in different retained chunks.
* Four length-nine words are impossible even for an XOR of **two** Lucas words:
  \[
  011010110,\quad110110110,\quad101101101,\quad011011011.
  \]
  To certify this, decompose a consecutive length-nine argument interval into low bits modulo 16 and high bits. The interval crosses at most one multiple of 16. A single word on it has a low mask \(j\in[0,15]\), a start residue \(s\in[0,15]\), and one allowed/forbidden bit on each side of that possible crossing (allowing all combinations only enlarges the language). Enumerating gives 74 single words, including zero. Their pairwise XORs omit exactly the four words displayed. This finite 16-based calculation is independent of the actual sizes of the low exponent, the shifts, and the sign tape; it covers all two-pulse cases in every aligned high slot. The forbidden set is closed under reversal.

Let \(U,V,W\) be respectively the number of occupied high slots, the number exhibiting both shorter motifs, and the number exhibiting one of the length-nine forbidden words. Then the number of pulses is at least \(U+V+W\). Even if a slot belongs to \(W\) but not \(V\), this inequality still charges at most the required number. Use separately minimized \(U,V,W\) over the shears and candidate block starts, which remains a lower bound for each actual aligned choice.

## Actual prime checks

Here \(U\) is the verified support bound in the cited certificate. \(V\) and \(W\) are the new low-word minima on the same initial prime labels. Zero entries, duplicate odd pulses, or cancellation between phases cannot increase the right-hand side of the minimum-pulse inequality.

| \(P,M,r\) | Prime labels read | Min \(U\) | Min \(V\) | Min \(W\) | Forced odd tolls |
|---|---:|---:|---:|---:|---:|
| 128,1024,63 | 262,272 | 1,024 | 1,019 | 164 | 2,143 |
| 512,2048,255 | 2,097,664 | 2,048 | 2,048 | 1,316 | **5,156** |

For \(P=512\) the minimum nine-bit count is attained at \(s=473\), block start \(w=1877\); every candidate still has both shorter motifs in every high slot. By the [first-failure collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), if the last black depth is at most 255 and \(n\ge2,097,919\), an orange first failure would need a raw half-gap of at least \(5156+2\) in the corresponding band, hence an actual prime gap of at least **10,316**. This is a finite input certificate with an unbounded extension in \(n\) but fixed collar cap. It does not handle a last-black depth growing with \(n\).

## Replay of the new low-word counts

Use the sieve and sliding row Pascal transforms from the cited original certificate to get \(C[y][w]\), the high-coefficient word packed over \(M\) positions for a physical column \(y\) and row start \(w\). For each \(w\), set \(A_y=C[y][w]\), \(B_y=C[y][w+1]\). In a series \(X=A\) or \(B\), the bitset of positions observing a pattern \(v\) starting at column \(y\) is
\[
   \bigwedge_{j=0}^{|v|-1}
      \begin{cases} X_{y+j},&v_j=1,\\ \neg X_{y+j},&v_j=0.\end{cases}
\]
Use the \(M\)-bit mask to implement complements. Take OR over valid starts in the following closed intervals, shortening each interval by pattern length minus one at its right endpoint:
- if \(s\ge r\), use \(B\) on \([0,s-r-1]\) and \(A\) on \([s+1,P-1]\);
- if \(s<r\), use \(A\) on \([s+1,P+s-r-1]\).

The two intervals in the first case are kept separate, so no claimed motif crosses a physical chunk boundary. Use prefix/suffix ORs for that case and a sparse-table OR at fixed length for the second. Popcount the intersection of \(11\) and \(101\) flags for \(V\); popcount the union of the four nine-bit flags for \(W\). Minimize over all \(s=0,\ldots,P-1\) and \(w=0,\ldots,M\). The nine-bit forbidden list can be independently replayed by letting \(j,s=0,\ldots,15\), the two high gates range over four assignments, and at position \(i=0,\ldots,8\) setting the bit exactly when its gate for \(\lfloor(s+i)/16\rfloor\) is on and \(j\subseteq(s+i)\bmod16\). Taking all pair XORs leaves the four codes 214, 219, 365, 438 with index zero on the left.

## Archive transfers

- [Rule 30 optimal six-bit context compression](../05-knowledge/results/rule30_six_bit_optimal_context_compression_20261209.md): a small exact finite language can prove a new query is forced after two coarse tests pass.
- [Signed Mathieu hexads and the mod-19 half-clock](../05-knowledge/results/aliquot_period20_mathieu_hexads_signed_mod19_20261209.md): phase alignment comes first; only then does counting multiplicity distinguish sources sharing an orbit.
- [The two 64-cubes and a sharp 27-state read](../05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md): use a fixed marked decoder within each phase instead of identifying equal totals with equal states.
