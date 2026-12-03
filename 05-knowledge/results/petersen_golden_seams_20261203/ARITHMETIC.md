# The integer cost of carrying the golden phase

At an integer output $N$, retain its operation label and both parents. Sum and product exchange the selected parent by $x\mapsto N-x$ and $x\mapsto N/x$. Their real projective composition $F_N$ has eigenvalue ratio $\rho_N=(N-2+\sqrt{N(N-4)})/2$ when $N\ge5$. The existing two-mirror theorem gives an integral affine change of scale taking the real $k$-fold motion at $N$ to the one-step motion at $2+\rho_N^k+\rho_N^{-k}$. It also classifies the finite graphs left by the proper integer-parent filter. The question here is whether a different lattice identification can avoid the index of that affine change. [THM-362, natural operation graph shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md), [THM-2422, swap-fixed operation fibres](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md), [two-mirror theorem and integral rescaling](../integer_decomposition_geometry_20261203/OPERATIONS.md).

## The minimum index for every starting node

**PROVED.** Write
\[
B_N=\begin{pmatrix}N&-N\\1&0\end{pmatrix},\qquad
M_N=B_N^2/N=\begin{pmatrix}N-1&-N\\1&-1\end{pmatrix}.
\]
Here $B_N$ represents $F_N$, while $M_N$ represents its square, with determinant one and trace $N-2$. For integers $N\ge5,k\ge1$, put $C=M_N^k$, $n=2+\operatorname{tr}(C)$, and let $q_0=0,q_1=1,q_{j+1}=(N-2)q_j-q_{j-1}$. Among all full-rank integer matrices $S$ satisfying $S M_n=C S$, the minimum lattice index $\lvert\det S\rvert$ is **exactly $q_k$**. More precisely their indices are
\[
 q_k\,|a^2-Nab+Nb^2|,\qquad (a,b)\in\mathbb Z^2,\quad a^2-Nab+Nb^2\ne0.
\]

**Proof.** With $e=(1,0)^T$, the pair $e,M_ne$ is an integer basis of determinant one. An intertwiner is determined by its value $v=(a,b)^T$ at $e$. Its value at $M_ne$ must be $Cv$, and these two prescriptions suffice by the common characteristic polynomial of $C$ and $M_n$. Cayley–Hamilton gives $C=q_k M_N-q_{k-1}I$. Taking determinants of the two image columns gives the displayed quadratic form. At $v=e$ the form is one. This proves both sharpness and the full description of allowable indices.

At $N=5$, set $\phi=(1+\sqrt5)/2$, $u=\phi^2=(3+\sqrt5)/2$, so $u^2=3u-1$. With $F_0=0,F_1=1$ and $L_0=2,L_1=1$ the ordinary Fibonacci and Lucas sequences, the trace and index are
\[
 t=\operatorname{tr}(M_5^k)=L_{2k},\qquad q=q_k=F_{2k},\qquad t^2-5q^2=4.
\]
Indeed $2u^k=t+q\sqrt5$ follows from the recurrence and holds at $k=0,1$. The first nontrivial identification, $n=9$ with $M_5^2$, requires index 3. An attaining matrix is $S=\left(\begin{smallmatrix}1&3\\0&3\end{smallmatrix}\right)$. The lost integral coordinate is observable already modulo 3 because $M_5^2$ is scalar there, and $M_9$ has lower-left entry one.

For the consecutive nodes 7, 8, 9 the traces of $M_N$ are 5, 6, 7. The respective eigenvalue fields are $\mathbb Q(\sqrt{21}),\mathbb Q(\sqrt2),\mathbb Q(\sqrt5)$, from discriminants 21, 32, 45. Their strict parent graphs are respectively $3P_2$, $P_3\sqcup2P_2$, $4P_2$. Restoring equal parents adds the sum loop at 4 for node 8 and the product loop at 3 for node 9. Thus the field calculation and the integer event calculation retain different information about those same addresses. In the repository's modular-curve comparison the level is instead the modulus of a group action. [Modular levels 7, 8, 9](../modular_789_bridge_20261116/MODULAR.md).

## Exactly which primitive Pythagorean pairs have fivefold hypotenuse?

Use the adjacent-parameter rail of the half-lattice construction. For every positive integer $x$ define $g_x=2$ for odd $x$ and $g_x=1$ for even $x$, and put
\[
 P(x)=(A(x),B(x),H(x))=(2x,x^2-1,x^2+1)/g_x.
\]
For $x>1$ this is a primitive right triangle. For odd $x$ a common divisor of its last two coordinates divides one, and for even $x$ it divides two with both coordinates odd. Dividing $P(x)$ by two is precisely the half-integer length normalization. [Half-lattice angular rails](../chanpak_49_443_half_lattice_angular_rails_20261203/README.md).

**PROVED.** For positive $q,t$ of the same parity, $H(t)=5H(q)$ if and only if $(q,t)=(F_{2k},L_{2k})$ for some $k\ge1$. In every case
\[
 B(t)=5B(q)+8/g_q.
\]
The initial solution gives the degenerate input $P(1)$. All subsequent solutions give two nondegenerate primitive triples.

**Proof.** The hypotenuse condition is $t^2-5q^2=4$. Multiplying $(t+q\sqrt5)/2$ by $u^{-1}$ gives the new pair $((3t-5q)/2,(3q-t)/2)$ in the order (trace, index). Both entries are integers, the first is positive, and the second lies in $[0,q)$ since $q<t\le3q$. The descent preserves the equation and ends at $(2,0)$. Reversing it gives exactly the claimed powers. Subtracting $5(q^2-1)$ from $t^2-1$ gives eight. The parity restriction fixes one denominator on the two sides. With mixed parities there are extra parametrizations, for example $H(7)=5H(2)$.

| Level $k$ | $q,t$ | $P(q)$ | $P(t)$ | Leg correction |
| ---: | --- | --- | --- | ---: |
| 2 | 3, 7 | $(3, 4, 5)$ | $(7, 24, 25)$ | 4 |
| 3 | 8, 18 | $(16, 63, 65)$ | $(36, 323, 325)$ | 8 |
| 4 | 21, 47 | $(21, 220, 221)$ | $(47, 1104, 1105)$ | 4 |

In particular, the smaller Pythagorean parameter is exactly the least lattice index in the intertwining theorem. The invariant equality of hypotenuses after rescaling and the exact correction on a leg have the same Pell equation as their source.

### Which other starting nodes can support this geometry?

**PROVED.** Fix an integer $N\ge5$ and positive integers $m,c$. Write $t_k=\operatorname{tr}(M_N^k)$ and let $q_k$ be the minimum index from the first theorem. Suppose that at **two distinct positive levels**, $t_k$ and $c q_k$ have the same parity and
\[
 H(t_k)=m H(c q_k).
\]
Then $m=5$ and, for a unique $j\ge1$,
\[
 N=2+L_{2j},\qquad c=F_{2j}.
\]
Conversely these choices work at every positive level, giving the pairs $(F_{2jk},L_{2jk})$. For unscaled index $c=1$, the unique starting node is 5. Among 7, 8, 9 only node 9 qualifies, and it requires $c=3$.

**Proof.** If $\rho>1$ is the larger eigenvalue of $M_N$, then $t_k=\rho^k+\rho^{-k}$ and $q_k=(\rho^k-\rho^{-k})/(\rho-\rho^{-1})$. Thus $t_k^2-N(N-4)q_k^2=4$ and $q_k$ strictly increases. The equal parity cancels the denominator in the hypotenuse, giving
\[
 (N(N-4)-m c^2)q_k^2=m-5.
\]
Two distinct levels force both sides to vanish. The remaining equation $(N-2)^2-5c^2=4$ has exactly the solutions classified above. For the converse $\rho=u^j$ and $(\rho-\rho^{-1})=F_{2j}\sqrt5$, giving the indicated pair at every level. Their parity agrees by the Pell equation.

## How much golden phase survives a negative Collatz word?

Use the magnitude $x>0$ of a negative odd integer. The ordinary odd numerator at $-x$ has magnitude $3x-1$. Prescribe a nonempty list $a_1,\ldots,a_s$ of positive numbers of halvings, with $E_j=\sum_{i\le j}a_i$, $E_0=0$, $E=E_s$. Its affine word is
\[
 W(x)=(3^s x-D)/2^E,\qquad
 D=\sum_{j=1}^s3^{s-j}2^{E_{j-1}}.
\]
The integer $D$ is odd. This is the prescribed word as a rational map. To specify an actual ordinary trajectory each division must give the stipulated odd output. [Negative cycle words and integer cylinders](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md).

**PROVED.** In $\mathcal O=\mathbb Z[\phi]$ extend that same affine word, viewed as a map on $\mathbb Q(\sqrt5)$. For every $k\ge1$,
\[
 W(u^k x)-u^k W(x)=D(u^k-1)/2^E.
\]
Write $v_2(z)$ for the largest $b$ with $z\in2^b\mathcal O$, for nonzero integral $z$. Then
\[
 v_2(u^k-1)=\begin{cases}
 0 &3\nmid k,\\
 2+v_2(k)&3\mid k .
 \end{cases}
\]
For $3\mid k$, the normalized quotient $(u^k-1)/2^{2+v_2(k)}$ is **one modulo two** in the residue field. On these levels the minimum lattice index satisfies $v_2(F_{2k})=3+v_2(k)$. The Pythagorean leg correction is 8 on exactly those levels, and 4 on all others.

**Proof.** The residue field is $\mathbb F_4$, where $u$ has order three. In the integral ring $u^3=5+8\phi$. Thus $u^3-1=4(1+2\phi)$. Raising a unit congruent to 1 modulo 4 to an odd power preserves the valuation of its difference from 1 as well as its leading binary residue. Squaring raises that valuation by exactly one and preserves the leading residue, from $(1+z)^2-1=2z(1+z/2)$. This proves both assertions about $u^k-1$. Finally $\sqrt5\,F_{2k}=(u^k-1)(u^k+1)/u^k$, and $u^k+1$ has valuation one when $3\mid k$. When $3\nmid k$, the same identity gives $F_{2k}$ odd, so the leg corrections follow. Direct substitution gives the affine identity. [Earlier finite golden clocks](../golden_moore_two_bank_number_system_20261203/README.md).

For an odd integer $x$ following the prescribed word, the algebraic lift at $u^k x$ has an integral endpoint iff $v_2(u^k-1)\ge E$. It has the prescribed full word with every division ending in the ordinary odd class $1\bmod 2\mathcal O$ iff $v_2(u^k-1)\ge E+1$. Sufficiency follows by applying the identity to every prefix. At the boundary $v_2=E$, the endpoint residue is $1+1=0$ by the leading-residue computation. A smaller valuation gives a nonintegral endpoint. This is a comparison in a rank-two ring with an indicated odd residue class. For $k>0$ the lifted start is an irrational algebraic integer.

**FINITE-EXACT at the Fermat prime. PROVED word conditions.** For the magnitude-17 circuit the seven odd sites in order are $17,25,37,55,41,61,91$, with valuations $1,1,1,2,1,1,4$. Hence $E=11,D=2363=17(3^7-2^{11})$. The first integral-endpoint level is $k=1536$. The first level reproducing the entire odd residue pattern is $k=3072$, and all such levels are its positive multiples. For $r\ge1$ whole circuits, the corresponding first odd-residue level is $3\cdot 2^{11r-1}$.

Modulo 65537 in the basis $(1,\phi)$, multiplication by $u$ takes $(a,b)$ to $(a+b,a+2b)$. Its order is $7282=2\cdot11\cdot331$. Binary powering gives $u^{7282}=(1,0)$, while the powers at exponents 3641, 662, 22 are respectively $(65536,0),(63882,14745),(32719,31759)$. Those three proper divisors certify the exact order. Thus the least level that retains both the entire 17-circuit odd residue itinerary and its starting value on this Fermat clock is
\[
 \operatorname{lcm}(3072,7282)=11{,}185{,}152 .
\]
More generally the least such level for $r$ circuits is $3641\cdot3\cdot2^{11r-1}$. This computation retains both coordinates of the algebraic integer.

## Two ordinary integer starts with the exact same threshold

**PROVED using the preceding finite order certificate.** Apply the repository's integer readout $\ell(a+b\phi)=a+2b$ to $u^k$. This gives $f_k=F_{2k+2}$, since $\phi^{2k}=F_{2k-1}+F_{2k}\phi$ for $k\ge1$. On the ordinary signed Collatz graph consider the two starts
\[
 X_k^-=-17f_k,\qquad X_k^+=17(f_k-2).
\]
They are symmetric about $-17$ and have opposite signs for $k\ge1$. For either start separately, and for every $r\ge1$, these two requirements together hold exactly when $3641\cdot3\cdot 2^{11r-1}$ divides $k$.

* Its actual odd-step valuation word begins with $r$ circuits of the word at $-17$.
* It starts at $-17$ modulo $65537$.

For one circuit the first positive level is **11,185,152**. After $j$ complete shared circuits the two signed deviations from $-17$ are $\pm 17(f_k-1)(2187/2048)^j$, $0\le j\le r$.

**Proof.** With a fixed word having $E$ halvings, two signed odd starts following it have endpoint difference $3^s/2^E$ times the initial difference. Both odd endpoints force divisibility of the initial difference by $2^{E+1}$. Conversely that divisibility guarantees an even difference at every stipulated odd endpoint by induction through the word. Here $E=11r$, so the two tests on either scalar start are exactly
\[
 f_k\equiv1\bmod 2^{11r+1},\qquad f_k\equiv1\bmod65537.
\]

To determine precisely what the scalar readout forgets, write $u^k=a+b\phi$ of norm $a^2+ab-b^2=1$. If $a+2b\equiv1\bmod m$, substitution gives $b(b-3)\equiv0\bmod m$. For $m$ a power of two, one of these factors is odd, so the other vanishes modulo $m$. The same alternatives hold for $m=65537$ by primality. Therefore the entire readout fiber consists of the two candidate points $1$ and $-5+3\phi=-u^{-2}$, both of which indeed have readout one. Modulo 4 the order of $u$ is three, since $u^3=5+8\phi$ and its reduction modulo two has order three. Thus $-1$ cannot be its power modulo 4, excluding $-u^{-2}$ at the dyadic address. The dyadic test is precisely $3\cdot2^{11r-1}\mid k$. On the Fermat clock the other candidate requires $k\equiv3641-2=3639\bmod7282$, which is odd. The dyadic test has already forced $k$ even. Hence the surviving Fermat condition is $7282\mid k$, giving the stated least common multiple. Applying the affine signed return equation yields the two deviations.

### Exactly what the tournament gate retains

Let $A_n$ count the strong rooted tournament isomorphism classes of order $n$ having exactly one Hamiltonian path ending at the root. In the repository's unique-terminal grammar the strong and unrestricted class counts evolve by the same two-coordinate matrix $\left(\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\right)$ that multiplies by $u$ in the basis $(1,\phi)$. Its proved formula $A_n=F_{2n-4}$ gives two exact tournament interpretations of our variables,
\[
 q_k=A_{k+2},\qquad f_k=A_{k+3}.
\]
For example orders 7, 8, 9 have respectively $55,144,377$ such strong rooted classes. Thus the twin integer starts can be calculated by counting rooted tournament isomorphism classes of the indicated order. The unique-terminal grammar distinguishes the statistic of a single class from this count of all classes. [Unique-terminal tournament grammar](../overnight_chanpak_moore_20261126/UNIQUE-TERMINAL-GRAMMAR.md).

The physical 73-gate in the Fermat switch has start $H=73(h+R)-17$ when its left rooted tournament has terminal count one. Here $h$ counts all Hamiltonian paths of the left component and $R$ counts the rooted two-path covers in the join law. Impose its necessary starting class $H\equiv-17\bmod73$ on the positive twin $H=X_k^+$. Its scalar condition $f_k\equiv1\bmod73$ again gives the two algebraic candidates $1,-u^{-2}$. The order of $u$ modulo 73 is 74, since $u^{37}=-1$ by direct powering, 37 is prime and $u^2\ne1$. Hence the permitted exponents are 0 and 35 modulo 74. The dyadic word excludes the odd choice. The **first** twin level simultaneously retaining the one-circuit word, the 65537 mark, and the 73-gate residue is therefore
\[
 \operatorname{lcm}(11{,}185{,}152,74)=413{,}850{,}624 .
\]
At such a level, using that physical gate to realize the positive twin requires a single unit-ended left tournament satisfying $h+R=17(A_{k+3}-1)/73$. This gives a specific required integer profile coordinate. The recurrence for the number of isomorphism classes supplies no realization of that coordinate inside any one class. [Fermat switches and the 73-gate](../five_site_fermat_lifts_20261203/LIFTS.md).

**Reproduction.** Run `python3 -B 05-knowledge/results/petersen_golden_seams_20261203/arithmetic_check.py` at the repository root. The replay covers the exact lattice formula through node 40 and level 16, Pell pairs for smaller parameter at most 100,000, binary valuations through level 512, the actual 17-word and its first accepted or rejected boundary levels, the order certificate modulo 65537, and scalar-readout fibers through full periods at 4096, 65537, and 73.
