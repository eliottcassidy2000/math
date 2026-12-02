# Mod four hides the exchange; mod eight reads it; mod sixteen reads its interactions

The [Kakeya flip-face test](../chanpak_kakeya_flip_face_bits_20261202/README.md) separates geometric support from the first surviving bit. This note connects it to the old mod-eight archives and extends the [Moore diagonal-fugacity calculation](../moore_chanpak_counts_20261124/moore-diagonal-fugacity.md). The shared operation is to keep a marked symmetry through a reduction, then ask which statistic survives at the next modulus.

## The next bit of a self-converse tournament

Let \(\alpha\) be an involutive anti-automorphism of a tournament. It has at most one fixed vertex: an arc between two fixed vertices would have to reverse itself. On directed odd cycles, \(\alpha\) acts by applying the vertex map and reversing the cyclic order. In the following definitions, pack always means vertex-disjoint:
 
- \(F\) is the number of fixed odd cycles and \(O\) the number of exchanged cycle pairs.
- \(J\) is the number of exchanged pairs whose two cycles are disjoint.
- \(R\) is the number of size-two pack orbits of length two.
- \(K\) counts a fixed odd cycle together with an internally disjoint exchanged pair, all three cycles disjoint.

Then for the ordinary Hamiltonian-path count,
\[
H\equiv 1+2F+4(O+J)+8(R+K)\pmod{16}.
\]
Indeed [Grinberg–Stanley's cycle-pack identity](https://arxiv.org/abs/2307.05569) weights packs of size \(j\) by \(2^j\). The singleton count is \(F+2O\). No two fixed odd cycles can be disjoint, since both use the single fixed vertex. Thus the size-two count is \(J+2R\). The size-three count reduces modulo two to its fixed packs, each exactly one fixed cycle and one exchanged pair. This gives the congruence. More generally the exact pack polynomial splits as the polynomial of fixed packs plus twice the orbit enumerator of nonfixed packs. In the fixed polynomial one chooses compatible cycle orbits as whole units; weights are \(z\) for a fixed cycle and \(z^2\) for an internally disjoint pair. This version applies to any \(\alpha\)-closed marked family, without identifying its count with the ordinary \(H\) unless all odd cycles are included.

On an even-order board \(F=K=0\). Put \(I=O-J\), the number of exchanged pairs whose cycles intersect. In this case
\[
H\equiv 1+4I+8(J+R)\pmod{16}.
\]
The mod-eight bit is precisely \(I\bmod2\). Its local test uses single cycles only: a cycle meets its reflected copy exactly when it uses both sites of a mate pair. To see the next bit, choose a representative \(C_u\) from each exchanged orbit. Between distinct orbits \(u,v\), the parity of the contribution to \(R\) is
\[
d_{uv}=[C_u\cap C_v=\varnothing]+[C_u\cap\alpha C_v=\varnothing]\pmod2.
\]
Changing a representative interchanges the two tests. With orbit-selection bits \(x_u\), the mod-sixteen term after subtracting the linear contributions from \(I,J\) is \(8\sum_{u<v}d_{uv}x_ux_v\). This is a quadratic compatibility test for selecting whole marked orbits. It is **not** a claim that physical arc flips independently select those orbits.

A direct Hamiltonian-path DP and independent cycle enumeration give actual counterexamples to lifting the mod-eight state for free. Orient pair \(i<j\) forwards when its bit is one, with bits in lexicographic pair order and \(\alpha(i)=n-1-i\).

| Order | Masks | \(H\) | Common \((F,O,J)\) | \(R\) | \(K\) |
|---|---|---|---|---|---|
| 7 | 1040, 1180693 | 85, 77 | (6,12,2) | 2, 1 | 0, 0 |
| 8 | 69206026, 134348817 | 57, 33 | (0,6,2) | 3, 0 | 0, 0 |

Both pairs are indistinguishable modulo eight by the full three-count state, yet differ modulo sixteen. Replay exhausts this involution's boards through order seven and stops at the first qualifying order-eight pair.

## What transfers from older sessions

1. **Collatz and the Pythagorean spine.** The [November 15 mod-eight dictionary](../chanpak_mod8_synthesis_span3_20261115/README.md) and [November 28 Mills and Pythagorean clock](../chanpak_collatz_pythagorean_mills_20261128/README.md) already separate mirror and doubling. For an even-order self-converse tournament set \(h=H\). As \(h\equiv1\bmod4\), there is one precise common bit:
   \[
   (-1)^I=(2/h)=\operatorname{sgn}(x\mapsto 2x\text{ on }\mathbb Z/h)
   \]
   by the supplement to quadratic reciprocity and Zolotarev's sign rule. When \(I\) is even, \(v_2(3h+1)=2\); when it is odd, \(v_2(3h+1)\ge3\). On the Berggren spine \(P(h)=(h,(h^2-1)/2,(h^2+1)/2)\), the middle leg behaves oppositely: its valuation is at least 3 for \(I\) even, and exactly 2 for \(I\) odd. Use valuation infinity at \(h=1\). This is a sign equality and a one-step transport, not an identification of the individual permutations or a Collatz descent.
2. **Cullen–Woodall and Paley/Golay.** The [signed Cullen–Woodall clocks](../cullen_woodall_signed_collatz_clocks_20261127/README.md) sit on the other test axis: for \(n\ge3\), \(n2^n+1\) and \(n2^n-1\) have residues \(1,7\bmod8\). Their \((2/\cdot)\) agree but their \((-1/\cdot)\) differ. In the even-order self-converse tournament case, \((-1/h)\) is instead locked at \(+1\) while \((2/h)\) can change. For Paley primes \(p\equiv3\bmod4\), it is this doubling sign that tells whether multiplication by two preserves or reverses the Paley arrows. The class \(7\bmod8\) is the preserving one in [the repo's Paley gauge to Golay ladder](../../../01-canon/theorems/THM-481-paley-gauge-generates-gleason.md); see [Kim–Solé](https://link.springer.com/article/10.1007/s10623-008-9173-y) for the extended QR construction. There is also a concrete parallel to the loss at the next bit: on a doubly-even binary code, the polarization of \(q(x)=\mathrm{wt}(x)/4\bmod2\) is \(|\operatorname{supp}(x)\cap\operatorname{supp}(y)|/2\bmod2\), so weight divisibility by four alone does not determine the interaction. This polarization need not be bilinear. The orbit-selector polynomial above is genuinely quadratic, with its own disjointness entries.
3. **Pollock's shared term budget.** The [Cullen–Woodall/Pollock orbit work](../cullen_woodall_pollock_orbit_exact_20261129/README.md) keeps both signs on one host. There is a direct two-term residue analogue: for tetrahedral numbers \(T_a=\binom{a+2}{3}\),
   \[
   T_{a+b}+T_{a-b}=2T_a+(a+1)b^2.
   \]
   Increasing \(b\) by two while keeping all indices nonnegative preserves both the number of terms and their index sum. The value change is \(4(a+1)(b+1)\); it is always hidden modulo four, and visible modulo eight exactly when \(a,b\) are even. This is a valid two-slot repair inside a five-term representation, but does not show that every target admits the required pair or that the absolute change is four.
4. **Moore spectral split.** The rooted [local Smith calculation](../moore57_switching_flags_20261124/LOCAL-SMITH.md) uses a fiber sum-zero splitting at five. At two one can instead isolate the even adjacency eigenvalue directly. In any of Petersen, Hoffman–Singleton, or a putative degree-57 graph, the even eigenvalue \(e\) differs from the two other eigenvalues \(u,v\) by odd numbers. So
   \[
   P_e=(A-uI)(A-vI)/((e-u)(e-v))
   \]
   is an integral projector over \(\mathbb Z_2\). On its image \(A=eI\); on its kernel \(A\) is invertible (using its quadratic relation with unit constant \(uv\)). For Petersen \(e=-2\) has multiplicity 4, for Hoffman–Singleton \(e=2\) has multiplicity 28, and conditionally for degree 57 \(e=-8\) has multiplicity 1520, from the trace. Thus the 2-primary adjacency cokernels are respectively \((\mathbb Z/2)^4,(\mathbb Z/2)^{28},(\mathbb Z/8)^{1520}\). In degree 57 the projector itself reduces to \(I-A^2=I+A-J\pmod8\). This gives a separate structural instance where the visible parity kernel does not tell the depth: the same 1520-dimensional sector lifts freely to the kernel mod eight, and its first obstruction is at sixteen. This is conditional linear algebra, not a graph construction or disproof.

## Consequence for physical edits

A search confined to mate-arc flips of a fixed-point-free self-converse board cannot make a \(+2\) step; staying inside the same anti-symmetry leaves all counts at 1 mod 4. Its mod-eight test can use intersecting cycle orbits rather than enumerating packs. Its mod-sixteen test cannot use only the three old marginal counts, even at eight vertices. A separate limitation is the [Kakeya spanning-face law](../chanpak_kakeya_flip_face_bits_20261202/README.md): for an unrestricted spanning linear forest on even order, substituting many physical arcs together hides the single-cycle layer regardless of symmetry. These are distinct mechanisms with the same output modulus. A next exact-height test is to break the anti-symmetry on one chosen pair, then seek a common pinned completion with nonzero single-cycle response while controlling the cycle-pair interaction. No Chan–Pak target is filled by these congruences alone.
