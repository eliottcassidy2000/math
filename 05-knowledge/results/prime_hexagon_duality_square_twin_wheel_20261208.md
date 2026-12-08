# The prime hexagon, the integral duality square, and the two twin-sandwich tests

Builds on [the pentagon and six-functor tests](mac_lane_six_functions_quartet_ports_20261208.md), [the Artin finite-place sector](gestalten_absolute_artin_shtuka_first_sector_20261208.md), [the 27-address sandwich](twin_sandwich_27_projective_odometer_20261206/README.md), and [the paired wheel](simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md). This gives an exact finite arithmetic model, not a claim of a new Gestalten identification or of infinitely many twin primes.

## 1. Two distinct marks are needed: support and depth

For three labeled prime localizations, the six orderings form the adjacent-swap hexagon. With \(L_p=(-)\otimes^L\mathbb Z[1/p]\), the two length-three routes \((12)(23)(12)\) and \((23)(12)(23)\) give the same tensor reordering. All vertices have the same localized output and the same comparison after stabilization on one marked tensor product. Repeating a localization can still obey the hexagon: when labels coincide the unlabeled hexagon degenerates, but that does not turn it into a statement about integral duality. The new issue is that localization forgot the integral fiber.

To read integral overlap use \(C_m=\mathbb Z/m\) and derived tensor. For positive \(m_1,\ldots,m_k\) and \(g=\gcd(m_1,\ldots,m_k)\), a Koszul model of \(C_{m_1}\otimes^L_{\mathbb Z}\cdots\otimes^L_{\mathbb Z}C_{m_k}\) has differential the row \((m_1,\ldots,m_k)\) on the exterior generators. A unimodular change of generators reduces that row to \((g,0,\ldots,0)\). Thus the homology in degree j is \((\mathbb Z/g)^{\binom{k-1}{j}}\) for \(0\le j\le k-1\), with an exterior-algebra presentation after choosing the basis change. In particular distinct prime fibers are orthogonal, and ordinary pairwise CRT is not supposed to create a nonzero derived *intersection* between distinct primes. Compare the [Stacks Project on the Koszul model](https://stacks.math.columbia.edu/tag/0621).

- For \((2,3,6)\), the degree-six packet is \(C_2\times C_3\). The pairs (2,6) and (3,6) each meet on the corresponding prime; (2,3) and the triple have zero overlap. The two different supports must be marked even after choosing an order for the comparison.
- For \((2,4,8)\), all three packets use the *same* support. Their joint homology over \(\mathbb Z\) has dimensions \(1,2,1\) over \(\mathbb F_2\); pairwise CRT cannot split it. Neither box is a model for why reciprocals of 2,3,6 sum to one; that is a separate counting/angle reading.

The integral duality square is explicit. Put \(\lambda_{p^a}(x,y)=xy/p^a\in\mathbb Q/\mathbb Z\). Against this perfect pairing, reduction \(r:C_{p^b}\to C_{p^a}\), \(b\ge a\), is adjoint to \(\iota:C_{p^a}\to C_{p^b},\ y\mapsto p^{b-a}y\):
\[
 \lambda_{p^a}(rx,y)=\lambda_{p^b}(x,\iota y),\qquad r\iota=p^{b-a}.
\]
The label \(p^{b-a}\) is the retained integral carry (each adjacent step on 2→4→8 writes a 2). Equivalently the dual of \(C_n\) over \(\mathbb Z\) is \(C_n[-1]\), not an unshifted finite vector space. A mark that sharply distinguishes depth one from depth >1 uses relative reduction: for \(1\le a<b\), the free resolution of \(C_{p^a}\) over \(C_{p^b}\) has alternating differentials \(p^a,p^{b-a}\), by their annihilators. Tensoring down to \(C_{p^a}\) leaves alternating 0 and \(p^{b-a}\). Hence every positive Tor group has order \(p^{\min(a,b-a)}\), whereas at \(a=b\) all positive Tor groups vanish. In particular the residue field over \(C_{p^b}\) has a nonzero Tor class in every degree when \(b>1\), unlike the identity case \(b=1\). Looking only at the base-\(\mathbb Z\) shift on \(C_{p^b}\) does not tell you the exponent.

## 2. The hexagon is flat, but integral duality keeps a reciprocity sign

If \(n=ab\) with \((a,b)=1\), the CRT splitting of \(C_n\) is orthogonal for \(\lambda_n(x,y)=xy/n\bmod\mathbb Z\). The two induced pairings are, however,
\[
 \lambda_n|_{C_a}=\frac{b^{-1}xy}{a},\qquad
 \lambda_n|_{C_b}=\frac{a^{-1}xy}{b}
\]
where inverses are taken in their respective moduli. Proof: the idempotent embedding of the a-part is \(x\mapsto e_a x\) with \(e_a=b(b^{-1}\bmod a)\); use \(e_a^2=e_a\) modulo n, and \(e_a e_b=0\). The formula for more than two packets uses the inverse of the complementary product and does not depend on the bracketing. This is coherent base change with a *nontrivial integral pairing*, not failure of the CRT hexagon.

Already \(6=2\cdot3\) has the standard form on its 2-part and **minus** the standard form on its 3-part. No rechoice of generator of \(C_3\) removes the minus, because every unit square there is 1. More generally an odd primary summand \(C_{p^e}\) with complementary factor \(M_p=n/p^e\) has standard pairing iff \(M_p\) is a square unit modulo p (Hensel). For odd squarefree n whose primes are all \(3\bmod4\), draw \(p\to q\) iff \((q/p)=+1\); reciprocity makes this a tournament. The squareclass of the twist at p is exactly \((-1)^{\operatorname{indeg}(p)}\). Hence on three such primes a directed triangle makes all three local forms nonsquare, whereas a transitive triangle makes exactly one nonsquare. This is a genuine comparison between the tournament-type readout and the integral duality square; there is no conjectural identification of primes with abstract arrow directions in it.

## 3. Put it on the two sandwich flanks

For every even center m the three labels \(m-1,m,m+1\) are pairwise coprime. The symmetric base-change test therefore succeeds for **all even centers**, including the composite ones. On \(C_{m^2-1}\), multiplication by m is an isometric involution with + and − eigenspaces exactly the \(m-1\) and \(m+1\) packets, because \(m\equiv1,-1\) there. The projectors are \((1\pm m)/2\) in the odd modulus. These are marked packets, not claims that a packet is connected or reduced.

When both flanks are primes, say \(a=m-1,b=m+1\), the two squareclasses in the last section are equal by quadratic reciprocity (one prime is 1 mod 4). Their common value is \((2/a)\), since \(b=a+2\), so it is positive precisely for \(m\equiv0,2\bmod8\). When the flanks are composite and odd, the same rule holds for the two **aggregate cross-packet Jacobi symbols**. A packet can therefore retain its aggregate phase while splitting into several primary factors. The exact prime test separately needs a connected and reduced flank ring: a finite ring \(C_n\), \(n>1\), is connected iff n is a prime power and reduced iff n is squarefree.

At the dyadic cutoff, m=2 has the zero packet \(C_1\) and \(C_3\); m=4 has the actual twins (3,5) with *both* induced local pairings nonsquare; m=8 has (7,9), with both standardizable pairings but a genuine repeated-3 layer in 9. For every m outside \(6\mathbb Z\) and even, exactly one flank is divisible by 3; only m=4 can have both flanks prime. For dyadic \(m=2^r\), the 3-flank is \(2^r-(-1)^r\) with \(v_3=1+v_3(r)\). The inherited elementary cutoff follows because \(3^{1+v_3(r)}\le3r<2^r-1\) for \(r\ge4\); after 8 that flank also has another prime. Along \(m=6k\), both flanks avoid 2 and 3 to all powers. Their common aggregate duality phase is positive for \(k=0,3\bmod4\) and negative for \(k=1,2\bmod4\). It is not a prime certificate.

## 4. Sharp failure of any fixed prime bank, even after ruling out repeated factors everywhere

For every finite wheel and every one of the four mod-8 phases of even m, **a positive-density progression subfamily** of centers \(m\in6\mathbb Z\) passes that wheel, has the stipulated phase, and has **both** flanks squarefree and composite. Explicitly impose the even phase at 8, \(m=0\bmod3\), and \(m=0\bmod p\) for every odd wheel prime other than 3. Select two new primes \(u,v\ge5\) outside the wheel and impose \(m=1+u\bmod u^2,\ m=-1+v\bmod v^2\). CRT gives one class modulo M on which no square dividing M can divide either flank, and each flank has a designated prime to exponent 1. For large m both flanks exceed those designated divisors. For other primes q exclude \(m=\pm1\bmod q^2\); on the progression these remove exactly two local classes each. Truncating at Y gives the CRT density, and the large-square tail is at most \(O((X/M)\sum_{q>Y}q^{-2}+\sqrt X)\) among centers \(\le X\). The limiting absolute density of this family is therefore
\[
 \frac1M\prod_{q\nmid M}(1-2/q^2)>0.
\]
This strengthens the earlier finite-wheel composite adversary by imposing squarefreeness globally plus the exact duality phase. In small controls, 24 fails by \(25=5^2\); 36 already fails by the squarefree \(35=5\cdot7\); at 144 both \(143=11\cdot13\) and \(145=5\cdot29\) are squarefree composites. Thus neither a coherent distinct-prime hexagon nor the absence of any repeated-prime square can prove prime survival. The missing global test is whether each entire flank has **just one** primary packet, not whether the known packets glue or pair correctly.
