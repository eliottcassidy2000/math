# The same 7-adic return in a Moore tournament and the trefoil Berggren ray

2026-12-09. **PROVED:** the positive \(3:1\) square-block balances are a literal periodic-address subray of the primitive Pythagorean tree; an eightfold tree return has the same \(+35\bmod49\) voltage as two Collatz packets, with a common lift at every 7-adic level. A Moore tournament's observer Gram cannot see the voltage, while two marked root contacts recover it. **PROVED:** the same first digit removes 24 of the 56 possible exponent classes for a square discriminant; the full 7-adic square test has density \(17/32\). No implication for arbitrary Collatz cycles or constructions of missing Moore graphs.

Inheritance: [the packet first-order obstruction](collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md), [trefoil classification and dyadic first descent](collatz_stopping_square_block_pell_cylinders_20261209.md), [the Berggren ideal square and its inverse branches](petersen_berggren_89_chambers_20261208/README.md), [the Moore observer tournament](moore57_tournament_observers_20261124/moore-tournament-representations.md), [actual marked Petersen relays](a5_tournament_relay_petersen_20261208/README.md), and [binary sheet-return tests](moore_two_sheet_returns_and_collatz_20261129/README.md). Their common operation is composition before forgetting the sheet coordinate. The hostile is two distinct full transports with identical folded data and identical observer Gram.

## 1. Put the Pell step inside the actual ternary tree

Use column spinors \((m,n)\) and the Euclidean map \((m^2-n^2,2mn,m^2+n^2)\). With the previous \(A,B,C\) naming, the Berggren matrices are
\[
 A=\begin{pmatrix}2&-1\\1&0\end{pmatrix},\quad
 B=\begin{pmatrix}2&1\\1&0\end{pmatrix},\quad
 C=\begin{pmatrix}1&2\\0&1\end{pmatrix}.
\]
For \(m/n>1\) the three children have slopes respectively in \((1,2),(2,3),(3,\infty)\); their parent moves strictly reduce \(m\) on the admissible coprime opposite-parity lattice. In column composition the rightmost letter acts first.

For a \(3:1\) balance take the spinor \((X,h)=(3y,h)\) of norm \(X^2-69h^2=3\). It is positive with \(X>h\), coprime (any common divisor has square dividing 3), and of opposite parity since the norm modulo 4 gives \(X\) even and \(h\) odd. The entire positive orbit classified in the previous note is on this admissible lattice. Direct multiplication gives
\[
 \binom{108}{13}= (CCCBCAAA)\binom21,\qquad
 M=\begin{pmatrix}7775&64584\\936&7775\end{pmatrix}
   = CCCBCAAABCBAAACBCCCC.
\]
The two words have lengths 8 and 20. For a short certificate of the second product, split it as
\[
 (CCCBCAAA)\,(BCBAAACB)\,C^4 ;
\quad CCCBCAAA=\begin{pmatrix}83&-58\\10&-7\end{pmatrix},\quad
 BCBAAACB=\begin{pmatrix}137&42\\62&19\end{pmatrix}.
\]
The tree address, in chronological order, starts with AAACBCCC and then repeats the reverse of the displayed 20-letter matrix word. Thus the original trefoil spinor \((3,2)=A(2,1)\), giving \((5,12,13)\), is a literal ancestor of the Pell seed \((108,13)\). The seed's own triple is \((11495,2808,11833)\), not the same triangle. Every positive \(3:1\) balance is exactly one marked vertex at depth \(8+20j\) on this ray, \(j\ge0\); intermediate vertices of the ray are not included in that assertion. The norm can also be read backwards from the word:
\[
 \det\big(v,Mv\big)=936(X^2-69h^2),\qquad v=(X,h).
\]
This is invariant under \(M\) because \(\det M=1\). A word carries a specific quadratic invariant; counting its three letter multiplicities alone need not preserve even the underlying address.

## 2. The packet voltage and the eightfold tree voltage agree

For the shortcut Collatz map work at an odd-run start in coordinate \(z=n+1\). Write lengths \(6\cdot7^{s-1}a\) odd steps, \(6\cdot7^{s-1}b\) even steps, with \(s\ge1\). The inherited formula is
\[
 z\longmapsto z+7^s\big((4a-2b)z+2b\big)\pmod {7^{s+1}}.
\]
For the pair of packets \((a,b)=(1,1),(2,5)\), their slopes at first order are \(2,-2\) and their translations are \(2,10\), so the total is \(z\mapsto z+5\cdot7^s\). In particular the two words \(O^6E^6,O^{12}E^{30}\), each individually identity modulo 7, force the nonzero return \(+35\bmod49\). This is a return permutation of residue lifts, not a claim about return over the integers or a real growth test.

For the Berggren word on \((X,h)\), \(\sqrt{69}\bmod7\) generates \(\mathbb F_{49}\) as a **field**, whereas the residue rings for the packet are \(\mathbb Z/7^s\mathbb Z\). These are not interchangeable. The unit \(5+5\sqrt{69}\bmod7\) squares to \(\sqrt{69}\) and has order eight. Direct squaring modulo 49 gives
\[
 M^4\equiv\begin{pmatrix}-1&7\\42&-1\end{pmatrix},\qquad
 M^8\equiv I+7K,\qquad K=\begin{pmatrix}0&5\\2&0\end{pmatrix}\pmod7.
\]
Here \(K\) is the reduced first layer \((M^8-I)/7\bmod7\). Write \(v_j=M^j(108,13)^\top\), and \(Z(v)=(X+21h-3)/6\), the **last** integer of the balance. At the seed \(Z=63\). On \(v_{8t}\) we have \(h\equiv6\bmod7\) and
\[
 Z(Kv_{8t}+v_{8t})-Z(v_{8t})
 \equiv \frac{5h+42X}{6}\equiv5\bmod7.
\]
From \((I+7K_{\mathbb Z})^{7^{s-1}}\equiv I+7^sK_{\mathbb Z}\pmod {7^{s+1}}\), with the integral \(K_{\mathbb Z}=(M^8-I)/7\), it follows that
\[
 Z(v_{8(t+7^{s-1})})\equiv Z(v_{8t})+5\cdot7^s\pmod {7^{s+1}} .
\]
Thus the right-endpoint readout makes a commuting square with the packet permutation at every indicated level: the top arrow iterates the Pell word, the bottom arrow composes the scaled pair of Collatz packets. No equality of magnitudes is asserted. For general \(t-u\ne0\), taking a unit power after the \(7\)-power gives
\[
 v_7(Z(v_{8t})-Z(v_{8u}))=1+v_7(t-u).
\]
The right-endpoint residues of this ray therefore fill all multiples of 7 modulo every \(7^k\), one exponent modulo \(7^{k-1}\) per residue. For comparison, on the same subray the earlier dyadic isometry gives
\(v_2(Z(v_{8t})-Z(v_{8u}))=5+v_2(t-u)\), with \(Z\equiv31\bmod32\).
The Chinese remainder theorem makes the two clocks independent at every finite depth. In particular, at **any** prescribed allowed 7-adic phase of finite depth, one may take \(r\ge5\) and send the same endpoint through \(1^r0^{\lfloor r\log_2 3\rfloor+1-r}\). Infinitely many such balanced blocks then have true first descent \(\lfloor r\log_2 3\rfloor+1\), by taking their positive exponent sufficiently large in the combined residue class.

## 3. A Moore observer can see a connection which its Gram loses

Root the degree-seven [Hoffman–Singleton graph](https://doi.org/10.1142/9789812796936_0038) at \(o\). Diameter two and girth five give its exact Moore chart: seven disjoint branches, each consisting of a gateway at distance one and its six children at distance two. Label branches by \(x\in\mathbb F_7\), and the seven positions per branch by \(y\in\mathbb F_7\), with gateway \(y=0\). Identifying the 49 nonroot slots with \(x+7y\bmod49\) (using a representative \(0\le x<7\)), the first-layer packet permutations are exactly
\[
 P_{s,t}(x,y)=(x,y+sx+t),\qquad P_{s,t}(o)=o ,
\]
where the subscripts now denote the affine slope and drift in \(\mathbb F_7\). Composition adds \((s,t)\), and each branch is either fixed pointwise or rotates in a 7-cycle. Therefore the full fixed-point counts including \(o\) are \(50\) for the identity, \(8\) for \(s\ne0\), and \(1\) for a nonzero pure translation, while the branch quotient always reads identity. The same order-seven action can be read as the character \(\exp(2\pi i\,\ell(sx+t)/7)\) on the \(\ell\)-th sheet mode in branch \(x\). The constant mode never sees it.

Apply this permutation to **observer columns alone** in the prior literal 100-vertex tournament; the cross-layer orientations are the signed entries of \(H=2(A_G+I)-J\), where \(A_G\) is the Moore adjacency matrix. Each permuted cross-layer matrix \(H'=HP^{-1}\) defines another literal tournament, with the internal orders unchanged. The whole decoding Gram is unchanged:
\[
 H'H'^\top=HH^\top .
\]
But the row at \(o\), with the observer labels held fixed, tells **which** sheet in each branch is the gateway. Under the active permutation the positive gateway in branch \(x\) moves from 0 to \(sx+t\). Its signed arc row changes in 14 positions for a nonzero pure translation and 12 for \(s\ne0\). Reading the gateways at \(x=0,1\) therefore recovers the drift and slope, and two distinct branches are necessary if both are unknown. This is also a simple obstruction to interpreting a nontrivial packet as a Moore graph automorphism in this chart: a graph automorphism fixing the root and each branch must fix its unique gateway, and a nonidentity affine phase cannot fix every gateway. Keeping the Gram but forgetting the root's marked contacts loses precisely the interesting transport here.

There is a further finite hostile: the 49 root-row options themselves have pairwise edit distance 14 for equal slopes and different intercepts, and 12 for distinct slopes. These are the same two distances as the Moore neighborhood code at degree seven, but the nearest-distance graph is complete seven-partite (seven slopes), not the Moore graph. Equal distances alone do not recover the intersection law. Likewise one can put a nonzero total voltage on a named pentagon in a Petersen relay; the seven-sheet lift of that single cycle is a 35-cycle, whereas zero voltage gives seven pentagons. This is the same return law as the earlier two-sheet triangle/hexagon distinction, not a new Petersen automorphism.

## 4. A new consequence for the original discriminant triangle

The tree spinor always supplies a primitive Pythagorean triple. The **square-block discriminant itself** supplies an integer triangle only if
\[
 S_j=\frac{4h_j^2-1}{3}
\]
is an integer square, since \(W_{2h_j}=h_j^2S_j\). Here \(3\nmid h_j\) by the norm, so \(S_j\) is always integral. Using the eight residues \(h_r\bmod7=(6,3,3,6,1,4,4,1)\), all eight classes pass the square test at level 7. On \(r=0,3,4,7\) the square is a unit and hence lifts to a 7-adic square for every \(t\). On \(r=1,2,5,6\) it vanishes mod 7, and \(v_7(h_{r+8t}-h_{r+8u})=1+v_7(t-u)\): the derivative from \(K\) is \(2X_r\), nonzero by the norm (or the explicit eight residues). The difference
\[
 S_{r+8t}-S_{r+8u}=\frac43(h_{r+8t}+h_{r+8u})(h_{r+8t}-h_{r+8u})
\]
has the same valuation. Thus on each of these four resonant classes \(S\) fills \(7\mathbb Z_7\) one digit at a time. At mod 49 the only passing lifts have \(t\bmod7=1,2,4,5\), respectively, so exactly \(4\cdot7+4=32\) of 56 exponent residues pass. Uniformly within a resonant class, the proportion becoming squares in \(\mathbb Z_7\) is
\[
 \frac{1-1/7}{2}\sum_{k\ge1}7^{-(2k-1)}=\frac1{16}.
\]
The limiting exponent density of the local square gate is therefore \(17/32\). For the density passage, the only unresolved cylinders at finite modulus are those with a long zero prefix, and their total density tends to zero.

Actual integer-square directions are much thinner. With \(h\) odd, coprime \(2h-1,2h+1\) multiply to \(3S\), so if \(S\) is square the factors must be \(a^2,3b^2\) in that order (the first is 1 mod 4). Substitute \(h=(a^2+1)/2\) into the norm:
\[
 12 y^2=23(a^2+1)^2+4.
\]
The quartic on the right has four distinct complex roots, giving a smooth affine genus-one curve and finitely many integral points by [Siegel](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=283). The initial \(h=13\) passes and yields the original discriminant direction; uniqueness among the finite integer directions is not asserted. This is the precise information loss: the periodic address is an infinite primitive-triple ray, while the square-discriminant predicate is not invariant along it. The 7-adic sidecar detects the first failures, but no local density computation is an exhaustive integer classification.
