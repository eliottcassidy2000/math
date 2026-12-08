# A Frey sign that survives a Ferrers carry, and a depth clock that does not

This joins the [Cullen–Woodall 7-clock](../cullen_woodall_abc_overlap_20261207/README.md) to the [canonical cursor](../colored_ferrers_recursion_20261203/WORD.md), [ABC stripe lanes](../ferrers_zeckendorf_stripe_lanes_20261203/README.md), and [physical Fano-line Parikh vectors](../chanpak_fano_ferrers_gain_triangle_20261205/README.md). There are two comparisons: assigning the local sign to a **block phase** is exact and carry-compatible; evaluating a Frey curve at a **Fibonacci-valued index** produces a different, independent clock.

## 1. The correct sign on a Fibonacci tile is the local root number

At the three marked consecutive indices \(n,n+1,n+2\), \(n\equiv4\bmod21\), the Frey curves at 7 have multiplicative reduction nonsplit, split, split. On the Cullen arm the tangent squareclass is \(2\), on Woodall it is \(-2\). A split multiplicative place has local root number \(-1\), a nonsplit one \(+1\). Thus the local root-number packet is \(+,-,-\); the local product is \(+1\).

Align the even Fibonacci phase \(i\equiv0\bmod3\) with Woodall, and the odd phases with the two Cullen positions. On this assignment the local root number of the chosen phase is exactly
\[
\epsilon_i=(-1)^{F_i}.
\]
This is the character that descends through a carry:
\[
\epsilon_i=\epsilon_{i-1}\epsilon_{i-2}.
\]
A Zeckendorf cut of any row gives the product \((-1)^N\) by multiplying one character per tile. The raw split label \(+1=\text{split}\) is instead \(-\epsilon_i\); multiplying it per tile gives \((-1)^{N+s_Z(N)}\), which changes when a single merge changes the number of blocks by one. To use raw signs during a split, a minus must be recorded at the join. This is an exact switch from a carry-sensitive count to a carry-invariant reading, not a claim that elliptic curves glue by Fibonacci addition.

In the canonical ABC stripe the Parikh parity vectors of Fibonacci blocks from \(F_3\) onward cycle through \(101,111,010\) in \((A,B,C)\) order. This is the old Fano line, not the periodic coloring of individual cells. The sign is its linear functional given by sum of the coordinates. The even block has vector \(101\); the two odd blocks have \(111,010\), whose XOR is \(101\). The exceptional \(F_2\) vector \(001\) is off the line but still odd. This is why merging \(34=21+13\) multiplies two minus signs to plus, while \(55=34+21\) and \(21=13+8\) each retain a single minus. All three seed units A,B,C are odd despite having different colors; the colorless zero changes adjacency, not the parity character.

For split reduction of type \(I_{2e}\) the local Tamagawa number is \(2e\); for nonsplit \(I_{2e}\) it is 2. Thus on the three-index packet the local product of Tamagawa numbers reads \(8e_1e_2\) where \(e_1,e_2\) are the two Cullen depths, but is blind to a deeper Woodall hit. The discriminant, by contrast, reads all three depths. This is another exact example of forgetting a marked variable before composition. Use the standard [local reduction and Tate curve formulas](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf).

## 2. Actual Fibonacci-indexed curves have four depth lanes, not three successive hits

Now take the literal curve \(E_{F_i}\), no choice of phase assignment. The Fibonacci values mod 21 have period 16:
\[
0,1,1,2,3,5,8,13,0,13,13,5,18,2,20,1 .
\]
Over one ordinary index period, the bad Woodall residues are \(2,4,15\bmod21\), and the bad Cullen residues are \(5,6,10\bmod21\). This follows by testing \(n2^n=\pm1\bmod7\), with \(2^n\) determined by \(n\bmod3\). Thus \(E_{F_i}\) has bad reduction at 7 **only** for \(i\equiv3,5,11,13\bmod16\), with signs nonsplit, split, split, nonsplit respectively. There are no adjacent bad indices. These four lanes are not the assigned parity word from §1.

The lift works at every depth on each of the four lanes. Write \(M=\begin{pmatrix}1&1\\1&0\end{pmatrix}\), acting on \((F_{i+1},F_i)\). Modulo 7, \(M^8=-I\); modulo 3, \(M^8=I\). Modulo 49,
\[
M^{16}\equiv I+7A,\qquad A=\begin{pmatrix}4&1\\1&3\end{pmatrix}\pmod7 .
\]
The second component of \(A(F_{i+1},F_i)\) at \(i=3,5,11,13\) is respectively \(2,2,5,5\bmod7\). For every \(a\ge0\), the matrix binomial expansion gives \(M^{16\cdot7^a}\equiv I+7^{a+1}A\bmod7^{a+2}\). Under that step \(F_i\bmod3\) is unchanged. If \(F_i\) changes by a multiple of \(7^{a+1}\), \(Y_{F_i}=F_i2^{F_i}\) changes mod \(7^{a+2}\) by \(2^{F_i}\) times the change in \(F_i\), because the exponent change is also divisible by 3. The unit second component therefore chooses exactly one next digit. Inductively, for each of the four initial lanes and each \(k\ge1\), the valuation-\(\ge k\) addresses form exactly one class modulo \(16\cdot7^{k-1}\). At depth two they are respectively \(99,85,27,13\bmod112\) in the same order.

The modulus is coprime to 3 at every depth. Hence in *every* sign-and-depth lane each index phase mod 3 still occurs precisely once per joint period \(48\cdot7^{k-1}\); among those occurrences \(F_i\) is odd, odd, even. Each exact-depth lane, obtained by removing the next class, is also equally distributed across the three phases. This proves independence of literal Fibonacci parity and Frey sign/depth, not just that the periods look different.

An extra rigidity: the ordinary three-hit packet lives at \(n\equiv4,5,6\bmod21\), and among Fibonacci values only the middle residue 5 is present. Its depth-two condition is \(n\equiv25\bmod147\), whereas the two Fibonacci-indexed middle lifts give \(F_i\equiv26\bmod147\). Thus any Fibonacci-valued index that lies **inside the marked consecutive packet** has depth exactly one, even though arbitrary depths occur in the four literal Fibonacci lanes elsewhere.

## 3. Testing the whole physical Ferrers parity vector

This test does not collapse the three colors to odd/even. For the canonical right-edge word, use the inherited formula for its prefix Parikh parity \(P(N)\). Put \(\alpha=1/\varphi,\ L_N=\lfloor(N+1)\alpha\rfloor,\ q_N=N+L_N,\ d_N=1+L_N-L_{N+1}\), so
\[
P(N)=(q_N,\ N+d_N,\ q_N+d_N)\pmod2 .
\]
On any fixed arithmetic progression of row lengths modulo an odd number, parity of N splits equally. Inside each further parity class, the irrational rotation \((N+1)\alpha\bmod2\) is uniform on \([0,2)\). Consequently the parity of \(L_N\) is fair and independent of \(d_N\); \(d_N=1\) has probability \(\varphi^{-2}\) and \(d_N=0\) has probability \(\varphi^{-1}\). The \(\mathbb F_2\)-map from \((N,L_N,d_N)\) to \(P(N)\) is invertible.

In particular every one of the eight physical Parikh states occurs in every fixed marked Frey sign and exact-depth class, with its same limiting frequency: \(\varphi^{-2}/4\) when the A and C parities differ and \(\varphi^{-1}/4\) when they agree. Exact-depth classes are finite unions of odd-modulus progressions, so conditioning does not change this conclusion. Thus the old block phase yields a genuine carry-invariant sign model, but **even all three physical letter-count parities cannot predict the arithmetic sign or depth**. An actual mixed selector has to preserve both coordinates, not choose one as a proxy for the other.
