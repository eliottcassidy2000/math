# Chan–Pak: prescribe the residue, then place a protected +2 window near the absolute target

This extends [the protected 41/43 seam and its two-ended return](../chanpak_cube_two_ended_seam_20261209/README.md). The advance is to permit *every* binary contact word at both ends, not just uniform contacts. The same physical switch remains two apart. We solve all local placement conditions for the prime and sevenfold-prime lanes simultaneously with a quantitative absolute-height construction, but the last absolute step remains open.

## 1. All finite contact words, with no approximation

For a nonnegative integer \(A=\sum d_i2^i\), use its binary digits low-first at the right end. A digit 0 adds an ordinary sink; digit 1 adds a sink for the deletion but directs the new vertex to the apex. Use the dual rule at the left, with binary word \(B\). In particular zero bits at the high end have no effect on the count, although they may add actual vertices. Put
\[
C(A)= \sum_{0\le i<j}d_i d_j\,2^{j-i-1}+\sum_{i\ge0}d_id_{i+1}.
\]
The second sum is the adjacent-contact correction; omitting it gives the wrong Hamiltonian counts. It satisfies
\[
 C(2A)=C(A),\qquad C(2A+1)=C(A)+A+(A\bmod2),\qquad
 0\le C(A)<A\quad(A>0).
\]
So \(C\) is always even. For the last inequality the total contribution before the adjacency term is at most \(A-\operatorname{popcount}(A)\), and the adjacency term is at most \(\operatorname{popcount}(A)-1\).

The two physically realizable counts are
\[
H_\sigma(A,B)=41+2\sigma+57A+78B+120AB
 -15\big(C(A)+C(B)\big)-9(A\bmod2)-6(B\bmod2),
 \qquad \sigma=0,1. \tag{1}
\]
The same six continuation registers agree between the two charts. To prove this, keep the notation of the preceding seam, with \(K=15,L=120,Q=57,R=78,E=9,S=6\) initially. A right reversal digit \(d\in\{0,1\}\) gives \(Q'=2Q-Kd,\ E'=Kd,\ H'=H+d(Q-E),\ R'=R+dL,\ L'=2L\) and leaves \(S,K\) unchanged. For digit 1 these are the marked-seam equations. For digit 0, the new vertex ends its slot in every two-slot cover, doubling \(Q\); it can only be in the second slot for the read \(R\), so \(R'=R\); it ends all unmarked Hamiltonian paths and never ends at the apex. The first-step old \(E\) gives the parity term, and each subsequent old \(E\) gives the adjacency term. Summing the \(Q\) recursion gives the other part of \(C\). After the right word, the left reader has become \(R+LA\), giving the bilinear term \(120AB\). Left uses the dual identities.

## 2. Arithmetic programmable at all moduli

**Theorem.** For every modulus \(M\) and every odd integer \(N\) with \(\gcd(N,3)=1\) when \(3\mid M\), (1) produces a physical tournament count congruent to \(N\) mod \(M\), together with its protected neighboring count at distance two. If \(3\mid M\), one must use the 41 sheet for \(N\equiv2\bmod3\), and the 43 sheet for \(N\equiv1\bmod3\). This is also a necessary restriction of this specific bank: every variable term in (1) is divisible by 3. It affects neither prime lane outside the small prime 3. For plain counts, if a residue is divisible by 3, an ordinal product with copies of the directed triangle restores the removed power of 3 (then the neighbor spacing scales).

Write \(M=2^r m\) with \(m\) odd and let \(\tau\) be the order of 2 mod \(m\), with \(\tau=1\) for \(m=1\). A group of \(x\) occupied positions in one exponent class \(i\) mod \(\tau\), with pairwise gaps at least \(r+2\), gives \(A\equiv \alpha x\) and \(C(A)\equiv \tfrac12\binom{x}{2}\bmod m\), where \(\alpha=2^i\). Put all tags above position \(r\), and use disjoint bands to control the order between groups. Two groups in increasing positions with weights \(\alpha,\beta\) add a cross term \(\frac{\beta}{2\alpha}xy\) to the corresponding \(C\) read. In particular a group with cardinality zero at a given odd prime-power modulus is invisible there, including all its cross terms. This lets CRT choose chart *cardinalities* prime by prime without pretending that the exponent class itself can be independently chosen at every prime.

For any odd \(p\ne3,5\) take one chart pair with \(\alpha=1,2,4\) and \(\alpha\beta=1/8\) in the residue ring. A one-group chart on each end gives
\[
 h+(57\alpha+15/4)x+(78\beta+15/4)y
 -\tfrac{15}{4}(x^2-4xy+y^2),\quad h=41+2\sigma.
\]
The form \((x-2y)^2-3y^2\) is nondegenerate. At nonzero prescribed norm, it has a nonsingular solution: in the split case it is a product of independent linear coordinates, in the nonsplit case it is the surjective finite-field norm. Such a solution lifts to every \(p^j\) by the usual one-digit correction in a coordinate with nonzero derivative. The only possibly bad residue for one chart is its stationary value. At \(h=41\), the three stationary values are
\[
 -9437/80,\quad -114893/320,\quad -1639457/1280.
\]
Over denominator 1280 the first two differences against the first are 308580 and 1488465 up to sign, with gcd 15. Thus if \(p\ne3,5\) at least two exceptional residues differ, and one chart is nonsingular at the target. On the other sheet add 2 to every stationary value, with the same argument. For \(p=5\) take \(\alpha=1,y=0\); its derivative is \(57\bmod5\), and it is linear and onto mod 5. For \(p=3\), choose the fourth chart \(\alpha=\beta=1,\ x=y\). After subtracting the sheet base \(h\) and dividing by 3 the map is \(x\mapsto (95x+75x^2)/2\), linear and invertible mod 3 with unit derivative. These arguments program every compatible odd-part residue.

The group gaps and heights make all these contributions zero mod \(2^r\). To tune only that part, place isolated pairs of bits with gap \(k+1\) for \(1\le k<r\). Each pair gives \(C=2^k\) mod \(2^r\); gap at least \(r+1\) to the *other pairs* makes cross terms vanish. Use \(m\) copies of each selected pair type with the same exponent residues for each endpoint. The odd part sees all group cardinalities divisible by \(m\), including internal and cross contributions. The dyadic part gets the sum of the chosen \(m2^k\), giving arbitrary even \(C\bmod2^r\). Since 15 is odd and \(h,N\) are odd, these pairs prescribe the remaining target residue. This uses \(O(mr(\tau+r))\) extra digit positions, rather than requiring a separate pair for every unit of a dyadic residue.

## 3. Neutral carrier packets and simultaneous height control

A slightly different finite packet is useful. For every even residue condition on \(C\) at \(2^r\) and arbitrary \(C\) at \(m\), there is a packet \(P\) with the prescribed \(C(P)\) mod \(M\) and \(P\equiv0\bmod m\). Its width is bounded in terms of \(M\) alone. For \(m\) coprime to 3, take ascending position groups of weights \(1,2,1\), and cardinalities \(t,1,u\) modulo \(m\) with \(u=-2-t\). Their value is zero mod \(m\); their \(C\) is \((3t+4)/4\), so it is freely programmable. If the odd part has a power of 3, use two additional groups of weights \(1,-1\) at that prime power and both with cardinality \(t\); their \(C\) is \(-t/2\). The weight \(-1\) is available there as a power of 2 (2 has even order and the unique order-two unit is \(-1\)). Pad these group cardinalities by CRT to be zero at unused factors. The same dyadic pair design makes the wanted even correction without changing the odd part. This proves the packet claim without any hypothesis on a target word.

**Height theorem.** For fixed \(M\), every sufficiently large compatible target \(N\) has a protected witness pair with one member congruent to \(N\bmod M\) and within \(O_M(\sqrt N)\) of \(N\). One can get a member on either side of \(N\) by the same construction (not necessarily from the same pair).

Proof: take the seed words \(A_0,B_0\) programmed for \(N\bmod M\). Leave \(B_0\) fixed. At a distant location \(e\) on the right append the packet \(P(u)\), followed at distance \(w=O_M(1)\) from that location by an arbitrary word \(u\) divisible by \(m\). Fit the packet within width \(w\) with a padding gap of at least \(r+1\) before \(u\), and prescribe \(C(P(u))=-C(u)\bmod M\). Choose \(e\) greater than the existing word height by \(r+1\). Then
\[
 A=A_0+2^e v,\qquad v=P(u)+2^w u .
\]
The odd-part interaction between packet and new word vanishes since the higher word has value zero mod \(m\); the old word's interaction with the whole new word vanishes for the same reason. Their dyadic interactions vanish by the padding gaps. Both the extra \(A\) and its extra \(C\) therefore vanish mod \(M\). Since \(a=A_0\) is fixed, for \(A=a+2^e v\) the exact mixed-tag formula also gives
\[
C(A)=C(a)+v\operatorname{rev}_e(a)+C(v),\qquad
H_\sigma(A,B_0)-H_\sigma(a,B_0)=q_*2^e v-15C(v),
\]
where \(q_*=57+120B_0-15\operatorname{rev}_e(a)/2^e>42\), and the reflected fraction no longer depends on \(e\) once the base word fits. Here \(\operatorname{rev}_e\) reverses a binary string of exactly \(e\) places including leading zeros; the possible adjacency cross term is zero by the gap. Choose \(2^e\asymp\sqrt N\) and \(u\) the nearest permitted multiple of \(m\) to \((N-H_\sigma(a,B_0))/(q_*2^{e+w})\). The packet changes the leading count by \(O_M(2^e)\), and the entire \(C(v)\) term costs only \(O_M(N/2^e)\) by Section 1. Rounding costs \(O_M(2^e)\). To get a one-sided witness, move \(u\) by sufficiently many multiples of \(m\) in the appropriate direction; a bounded number in terms of \(M\) suffices and rounding does not affect the residue. The other sheet remains physically two away.

The modulus dependence matters. Nothing above licenses taking \(M>\sqrt N\) and declaring victory. The packets grow with the requested modular precision, and the residual is not known to fall below the modulus at the necessary scales. Nevertheless this construction puts the exact modular selector and the absolute approximation **in the same graphs** with the same continuation, rather than combining unrelated witnesses. The remaining Chan–Pak task is a finer physical repair or a denser height control that eliminates the residual entirely.

Run `node replay.js` for 200 independently counted physical tournaments and modular/neutral-packet tests for every compatible residue of each modulus through 81.
