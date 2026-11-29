# The 29-path flip has a Fibonacci family of flanks with gain two

**PROVED.** Start with the physical six-site reversal from masks 50 to 58, on the 29-path class participating in both size-six metagraph triangles. Use the common apex row 62. The old empty-right-wing case extends to an *arbitrary nonempty* left tournament \(W\), with arbitrary apex contacts. The signed gain throughout this construction is
\[
                 -2\sum_{v:\,v\to\mathrm{apex}} e_v(W),
\]
where \(e_v\) counts Hamiltonian paths ending at \(v\). Thus gain minus two has an exact class grammar, and every word in the grammar leaves a free binary parameter controlling the midpoint. The endpoint sum is also a complete test for the signed gain for every choice of contacts. The optional empty flank returns the original heights 51 and 49, already present at the singleton chart’s address zero.

## Derivation and normalization

Use an ordinal sum \(W\to R\) below a common apex. Here \(R\) is one of the two six-site cores. The flank points into the core on every cross arc. Write \((h,f,P,Q,S,T,K)\) for the seven-coordinate profile of a tournament below a marked apex. The first two entries count full paths and ordered two-path covers (empty slots allowed). \(P\) counts covers whose second slot starts at an apex outneighbor, and \(Q\) counts covers whose first slot ends at an apex inneighbor. \(S\) counts full paths ending at an apex outneighbor and \(T\) full paths starting at an apex inneighbor. \(K\) is the path count after adjoining the apex. In this notation the shared-apex join formula simplifies to
\[
 K(W\to R)=h_R K_W+h_W(K_R-h_R)+P_WQ_R+S_WT_R.
\]
For the two cores in this order the row-62 entries \((h_R,Q_R,T_R,K_R)\) are \((29,31,9,51)\) and \((29,31,11,49)\). Subtracting gives exactly \(-2(h_W-S_W)\), including contact patterns with zero height change. Thus the unit condition says there is precisely one full path ending at a site beating the apex. [Literal physical masks](../metagraph_interacting_blocks_20261129/NEUTRAL-FLIP.md) · [Shared-apex product](../chanpak_movable_exact_windows_20261114/MOVABLE_TRIPLES.md)

Reverse all arcs to identify the unit flanks with the [earlier Fibonacci receivers and their exact class counts](../chanpak_e31_physical_20261122/README.md). In the terminal convention used here, every earlier strong component must contribute exactly one full path, hence is a singleton. All the possible endings of full paths are in the terminal strong component, and each of its sites can be such an ending (cut a Hamiltonian cycle, or take the singleton). Exactly one such site \(v\) beats the apex and \(e_v=1\). The prefix singletons can have any arcs to the apex. This proves that the complete normalized data consist of a strong pointed tournament with \(e_v=1\), and an arbitrary left binary address \(X\ge0\). Leading zeroes of the address may be removed without affecting the counts.

The distinguished ending path fixes the order of all sites and kills every rooted automorphism. In that order, deletion of its last site exposes its unique predecessor as the smaller root. If this deletion is a transitive prefix of length \(a\) followed by a strong rooted core, the new root must beat every other site of the core and lose to the old root. At positive \(a\), it must beat the first prefix site to make the whole tournament strong; the other \(a-1\) orientations are free. With empty prefix it extends uniquely when the old strong core has at least three sites. This gives exactly one construction for each rooted isomorphism class. In agreement with the inherited enumeration, their counts at orders 1 through 9 are \(1,0,1,3,8,21,55,144,377\), with \(F_{2n-4}\) at \(n\ge3\). The new feature is the direct gain characterization for the marked 29 arc.

## Scalar midpoint for a rooted receiver

Now let \(W\) denote only the normalized strong receiver, with distinguished root \(v\). Write \(h,f\) for its one- and two-slot totals, \(s\) for the number of full paths starting at \(v\), \(q\) for full ordered two-slot covers with the first slot ending at \(v\), and \(p\) for those with the second slot starting at \(v\). For each address \(X\), the actual two Hamiltonian counts are \(M(X)+1\) for the first core and \(M(X)-1\) for the flipped core, where
\[
 \begin{aligned}
 C&=31f+29(h+q-s)-31p-10,\\
 H&=29h,\qquad Q=31f+29q,\qquad T=29s,\\
 M(X)&=C+H(g(X)-1)+QX+T(X\bmod2).
 \end{aligned}
\]
Here \(g(0)=1,\ g(2a+1)=g(a),\ g(2a)=g(a)+a+(a\bmod2)\) for \(a>0\).

Indeed, with the apex beating precisely the sites other than \(v\), its total over \(W\) is \(h-s+q\). Paths starting at the apex contribute \(h-s\), and the others have a first slot ending at \(v\) immediately before the apex. Further \(P_W=f-h-p\), \(Q_W=q\), \(S_W=h-1\), and \(T_W=s\). The join formula yields \(C\) after averaging. The unsigned and start coordinates at the joined core are respectively \(31f+29q\) and \(29s\), by the same product. Prepending the transitive prefix gives the scalar address law. For the singleton receiver it specializes to \((C,H,Q,T)=(50,29,91,29)\). A directed triangle gives a different chart even though both retain exactly the same arc gain.

Thus the midpoint parameter is physically independent from the gain. For any prescribed integer center the full search in this construction is finite. Each of the \(2^{n-1}-1\) nonempty subsets excluding the root can be the second slot of a full cover counted by \(P_W\). Consequently \(C=29K_W+22h+31P_W+9(h-1)-1\ge31(2^{n-1}-1)\); all terms added by \(X\) are nonnegative. The order and the address are therefore both bounded by the target. This gives an unrestricted decision procedure within the construction, though the entire large-target search has not been run.

## A second physical arc and the sharp 186-unit translation

**PROVED with finite-exact seeds.** The following pairs are receiver rows in their unique end-path order. The 29 arc retains gain two. Changing the displayed arc in the receiver shifts the midpoint by the stated amount **for every address**, while leaving the first arc in place.

| Order | First receiver | Second receiver | Receiver arc | First chart \((C,H,Q,T)\) | Midpoint shift |
|---:|---|---|---|---|---:|
| 7 | 62,28,24,16,32,78,31 | 62,28,8,16,36,78,31 | 2–4 | 14036,783,18267,261 | +186 |
| 8 | 126,28,56,48,32,66,158,63 | 126,28,24,48,32,70,158,63 | 2–5 | 48670,2059,63315,667 | +372 |

For instance the first receiver pair has the same \((h,f,q,s)=(27,564,27,9)\); its start-cover coordinate \(p\) drops from 153 to 147. The midpoint changes by \(31\cdot6\). Its two midpoint charts both give \(2\pmod3\) and so cannot reach \(E_{61}\equiv1\pmod3\).

**Sharpness.** Suppose two receivers differ in midpoint by a constant for every address. Evaluating at 0, 1, 2 and 3 forces all three coefficients \(H,Q,T\) to agree, since \(g(0)=g(1)=g(3)=1\) and \(g(2)=3\). The formula for \(C\) now gives \(\Delta C=-31\Delta p\). The midpoint is even, so \(62\mid\Delta C\). With equal-parity receiver orders one has the stronger \(186\mid\Delta C\), and the seven-site arc attains equality.

The extra factor of three comes from the [earlier rooted slot reciprocity](../chanpak_ternary_emptying_20261115/ROOTED_SLOT_RECIPROCITY.md). In the commutative squarefree ring let \(F\) count ordinary paths, including the empty path, and \(A_v,B_v\) nonempty paths starting or ending at \(v\). The inherited exact identities are \(F(x)F(-x)=1\) and \(-B_v(-x)=F(-x)A_v(x)\). Applying these to the marked 29 coefficients identifies the obstruction.

In characteristic three \(F^3=1\), hence \(F^2=F(-x)\). The full-support coefficients of \(F^2,FA_v,FB_v\) are \(f,p,q\) respectively. The rooted identity yields \((FA_v)(-x)=-F(-x)^2 B_v(x)\equiv-F(x)B_v(x)\pmod3\). Thus for every \(n\)-site tournament and distinguished site,
\[
                 f\equiv(-1)^n h,\qquad p\equiv(-1)^{n+1}q\pmod3 .
\]
With equal \(h\) and equal-parity orders, \(\Delta f=0\pmod3\), and equality of \(Q=31f+29q\) forces \(\Delta q=0\pmod3\). The rooted congruence gives \(3\mid\Delta p\). Every physical receiver arc retains its order, so the sharp divisibility applies. [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md)

**All moduli on the eight-site square.** The eight-site chart has \(\gcd(H,Q)=1\). Its first midpoint can realize every even residue modulo every positive modulus, while the receiver arc still shifts it by 372 and the core arc still shifts the endpoint by two. This is a specialization of [protected-address compilation](../chanpak_wheel_square_selector_20261117/CONGRUENCE.md). A direct short proof uses the block \(0^k1^k\). Write the modulus as \(2^r m\) with \(m\) odd. Take \(k\ge\max(r,2)\) with \(2^k\equiv1\pmod m\). Start from an odd address \(a\equiv-1\pmod{2^r}\) (at \(r=0\) the congruence is empty). Appending the block fixes the address modulo the whole modulus. It adds \((2^k-1)a+1\) to \(g\), which is 1 modulo \(m\) and 2 modulo \(2^r\). This works at every iteration. For desired even target \(N\), set \(d=\gcd(H,m)\) and initially choose \(Qa\equiv N-C-T\pmod d\). Such an odd address exists by the coprimality and the Chinese remainder theorem. The increments on the midpoint now generate the entire subgroup of multiples of \(d\) on the odd part and the entire even subgroup on the dyadic part. Their orders are relatively prime, so a single repetition count solves both congruences. This is an absolute independent physical translation and unrestricted modular selection. The exact integer crossing at \(E_{61}\) remains open.

## Bulk inversion of the binary tail

Fix a chart and target \(N\). The bounds \(1\le g(X)\le X+1\) put the address between \(\max(0,\lceil(N-C-T)/(Q+H)\rceil)\) and \(\lfloor(N-C)/Q\rfloor\). Split \(X=2^k a+b\), \(0\le b<2^k\), and write \(R_k(b)\) for the reverse of the complemented fixed-width suffix. For \(k>0\),
\[
 g(X)-1=g(a)-1+aR_k(b)+g(b)-1+(a\bmod2)[b<2^{k-1}].
\]
The identity follows by appending the suffix bits one by one. Each zero adds the current prefix and its parity. Summing the multiples of \(a\) gives \(aR_k(b)\); only the first suffix position can read the original prefix parity. Thus after removing \(C+Q2^ka+H(g(a)-1)\), the target residual is \(HaR_k(b)\) plus an error in \([0,(Q+H)(2^k-1)+H+T]\). If the latter upper bound is smaller than \(Ha\), a single division determines \(R_k(b)\), and hence all suffix bits. Substituting the full word certifies or rejects it. The code uses the largest such \(k\) guaranteed by the entire address interval.

**FINITE-EXACT at exponent 61.** The 610 normalized receivers of orders at most nine produce 609 distinct complete scalar charts. The only collision through nine has \((C,H,Q,T)=(113138,3161,145141,899)\). Its two nonisomorphic rooted receiver rows, in their unique ending-path orders, are \((254,124,248,16,32,72,152,314,127)\) and \((254,28,56,16,32,74,158,318,127)\). They give the same two absolute heights for *every* prefix word.

Across those 609 charts, all 784,334 eligible high prefixes with at most four runs miss \(E_{61}=2^{60}(2^{61}-1)\). Each check covers an unrestricted suffix of **48 to 56 bits**, depending on the chart. One explicit surviving unit-gain construction away from the target uses the eight-site receiver \( (126,252,56,112,96,64,132,61) \) and \(X=40564781126103129855781705765284\). Its midpoint exceeds \(E_{61}\) by 160,461,636,143,976. This is a witness, with no optimality assertion. For exponents 5, 7, 13, 17 and 19 the inverse also exhausts **arbitrary** words through receiver order nine, using respectively 1, 13, 4,186, 69,340 and 280,840 eligible high prefixes. Every search is empty. In particular the order bound above makes this an **all-receiver, all-address** obstruction at the perfect numbers 496 and 8,128 for this marked 29 chart. The four-run high-prefix search at exponent 31 also misses. An unrestricted high prefix or a larger receiver may behave differently. These are physical one-arc comparisons; the two blue neighbor relations of the original 29 class act on complement lines and supplied the choice of core.

Run `python3 -B exact_receivers.py` here. It generates the marked strong receivers in their canonical orders and derives their entire midpoint laws by exact subset DP.
