# A fixed contact row localizes the entire third-slot fiber

**PROVED with finite lemmas.** Use the [two-apex splice](chan-pak-spliced-independent-apices.md)
and its corrected three coefficients $c=(c_1,c_2,c_3)$ in the ordered-slot basis.
Write $x=c_3/2$. A contact word has letters $2u_i+v_i$; a legal row has no
adjacent ones. Its weight is its number of ones and its Nim sum is the XOR of
their one-based positions. Both quantities are retained on both rows.

Fix the entire nonzero second row $v$ and the integer $x$. We show where all
remaining variation must live. For legal rows the first possible variation
at fixed digital statistics occurs at span **seven** of $v$, regardless of
the total width. In one such switch both lower coefficients can be controlled
modulo every integer coprime to six **in difference**, independently of the
residue of the common $x$. At each choice the two actual words have identical
$x$ over the integers. Varying the residue prescriptions changes that integer.

## 1. An exact real and 3-adic cut

Write $v=0^a B0^d$, where $B$ starts and ends in 1 and has length $m$.
Split $u=USW$ with corresponding lengths. Use $U,V$ numerically for the
ordinary big-endian binary values of $U,B$, and put
$$
 F(y)=\sum_{i=1}^{|y|}2^{i-1}3^{|y|-i}y_i,\qquad
 X(S,B)=\sum_{i<j}2^{j-i-1}3^{m-j}(S_iB_j+B_iS_j).
$$
The third coefficient gives
$$
 x=3^d(F(B)U+X(S,B))+V F(W),\qquad
 0\le X(S,B)\le F(B)-V.
$$
Indeed split the pairs across the three fields. For each active $B_j$ the
earlier $S$ sites contribute at most $(2^{j-1}-1)3^{m-j}$, the later ones
at most $3^{m-j}-2^{m-j}$. Summing gives the bound. Since $0\le F(W)<3^d$,
$$
 U=\left\lfloor\frac{x}{3^d F(B)}\right\rfloor.
$$
Then $x\bmod 3^d$ forces $F(W)\bmod3^{\max(0,d-e)}$, $e=\nu_3(V)$.
Reading from the right, each next digit has a unit coefficient modulo three
after earlier digits are removed and the remaining sum divided by three.
Thus every site of $W$ except the first $\min(e,d)$ is forced.

All freedom is inside $m+e$ consecutive sites. A single contact has $m=1$,
$e=0$, so even the weight alone fixes its last free bit. More generally one
may pad a short $W$ by terminal zeros through $e$ digits, multiplying $x$ by
a power of three. With longer $W$, remove the fixed final digits using
$F(PQ)=3^{|Q|}F(P)+2^{|P|}F(Q)$. On removing the common prefix and tail,
equality reduces exactly to equality of the middle third readings on
$B0^e$. Weight and XOR contributions of common positions cancel.

**FINITE-EXACT.** For $m\le7$ the following are all collisions of the
resulting middle tests on legal rows, up to exchanging the two words.
The last column uses no exterior digits. Common exterior digits must of
course pass the boundary tests for legality.

| $B$ | $a\bmod4$ | competing $S$ with $e$ extra digits | middle $x$ |
|---|---:|---|---:|
|1001001|0|0010010 and 1001000|252|
|1010001|3|00010100100 and 00100010001|17658|
|1010001|3|10010100100 and 10100010001|33372|

The second case has $V=81=3^4$, so the additional four sites are genuine.
The [checker](../04-computation/experiments/chan_pak_localized_nim.py)
tests all legal $B$ of these spans and all legal competing rows of length
$m+e$. It suffices to try offsets modulo $2^{\lceil\log_2(m+e)\rceil}$.
Indeed the low bits are unchanged by a multiple of this period. In the high
bits the positions occupy at most two consecutive blocks. With equal
weights the number of changed positions is even, so the high XOR cancels
exactly when the changed positions in the second block are even in number,
independent of the block index.

## 2. The first switch moves actual heights

Take $B=1001001$, $S_0=0010010$, $S_1=1001000$. Use a legal $U$ starting
in 1, ending in 0, of length divisible by four. Use an empty or legal
$W$ starting in zero, with $d$ bits. The hosts are strong since the
first site is reached by the first apex and the second apex has a win.
Let $[W]$ and $[W^*]$ be its binary value and reversal at this width.
Writing $\Delta=c(S_1)-c(S_0)$, one has
$$
 \begin{aligned}
 x&=3^d(1009U+252)+73F(W),\\
 \Delta_1&=-36-158U-64[W^*],\\
 \Delta_2&=2^d(118+295U)+32[W],\qquad \Delta_3=0.
 \end{aligned}                                                   \tag{1}
$$
In either [nine-site quintic terminal](chan-pak-quintic-gaps.md)
the change of ordinary height is $809\Delta_1+17560\Delta_2$. It is
strictly positive because $|\Delta_1|\le 2^d(100+158U)$.
The same change occurs for either terminal, hence the two terminal
gaps $480x$ agree exactly. Appending the fixed sevenfold multiplier
inside the terminal preserves this rectangle after rescaling its slot
coordinates. The order of the changed heights remains strict there
since the ordinary two-slot count is at least the first.

Here is a finite linear certificate for (1). For every fixed suffix,
the [single-prefix law](chan-pak-single-prefix-inverse.md#1-the-one-reading-inverse)
makes the coefficient row of the form $A+LU+R f(U)$, where
$f(0)=0$, $f(2q+i)=f(q)+(1-i)(q+(q\bmod 2))$.
This follows coordinatewise by evaluation on transitive terminals of
orders one through three, whose three evaluation vectors span the space.
The cost row $R$ comes from deleting the first apex, so it agrees for the
two choices of $S$. Thus testing $U$ empty and $U=10$ suffices to establish
an affine difference in $U$ for each suffix.

For $W$ empty the two rows have
$$
 \begin{array}{c|rrr|rrr}
 &\multicolumn{3}{c|}{A}&\multicolumn{3}{c}{L}\\
 0&-39&-138&504&260&-1337&2018\\
 1&-75&-20&504&102&-1042&2018
 \end{array},
 \qquad R=(-39,73,0).
$$
The common cost row is the one-apex deletion formula on $B$.
For nonempty $W$ start at the compulsory zero and evolve the difference
of the two assignment-state vectors in the [exact transfer](../04-computation/experiments/chan_pak_two_apex_23_61.py).
In parallel evolve $(p,q,z,c)=(\Delta_1,\Delta_2,2^d,1)$ under an
appended bit $i$ by
$$
              (p,q,z,c)\mapsto(p-64iz,2q+32ic,2z,c).
$$
The checker closes the joint linear span of the two starting vectors under
both transitions by integer elimination. The rank is ten and every basis
vector reads $(p,q,0)$ on the coefficient difference. Linearity proves
the identity at arbitrary continuation length. The first equation in (1)
also follows immediately from section 1.

## 3. Independent control of the two motions and the common reading

**PROVED.** For any $q$ coprime to six prescribe $(x,\Delta_1,\Delta_2)$
arbitrarily modulo $q$. One pair of legal words above realizes those
residues. If also $\gcd(q,1250329)=1$, prescribe the actual lower
height with terminal $E_0$ simultaneously.

Indeed $W$ controls $([W^*],[W],F(W))$ independently modulo $q$ at
every sufficiently large width $d$. The columns on three consecutive
sites have geometric bases $2,1/2,2/3$ along the three rows. Their
Vandermonde determinant is a unit away from two and three. Repeat
each of the three columns at $q-1$ mutually separated positions using
a common period of the bases, with every reserved site at least two
apart and away from both boundaries. Taking initial segments realizes
the three coefficients without any adjacent ones.

Put $g=\gcd(q,73)$. First prescribe $U$ modulo $g$ so that
$3^d(1009U+252)\equiv x\bmod g$, possible since $73\nmid1009$.
Extend to any residue modulo $q$. Equation (1) now prescribes the three
readings of $W$, with the $F(W)$ condition solved modulo $q/g$ and
lifted arbitrarily. If controlling a height as well, take $d$ a multiple
of the order of two modulo $q$. The common cost row at that width is
$(-39,73\cdot2^d,0)$ by the same one-apex deletion, hence the scalar
coefficient of $f(U)$ is $-39\cdot809+73\cdot17560\equiv1250329\bmod q$.
This fixes the desired $f(U)$ residue uniquely. For the prescribed
$U,f(U)$ residues the [legal digit estimate, sections 1–2](chan-pak-twelve-count-sieve.md#1-keeping-the-address-distribution-in-the-main-term)
gives positive mass at every sufficiently large multiple-of-four width.
Use a fixed prefix 10, a free legal field and two final zeros. This proves
simultaneous realizability. The two inputs share the same $x$ exactly
within each construction, but controlling a residue does not prescribe
that integer in advance.

## 4. Eight simultaneous rough heights

For every sufficiently large multiple-of-four $n$, at least
$\gg\phi^n/n^8$ distinct common integers $x$ occur in the empty-$W$
family with all eight heights free of prime factors through $2^{\eta n}$
for an absolute $\eta>0$, where $\phi=(1+\sqrt5)/2$.
These are two choices of $S$, two quintic terminals and either no
multiplier or the lower sevenfold multiplier, giving four actual septuples
in addition to the eight heights. The $x$ are distinct as $U$ varies.

For each height, contract the three vectors $A,L,R$ with the corresponding
terminal. These eight scalar affine forms in $(U,f(U))$ have positive
linear and cost coefficients and coefficient gcd one, by the checker.
At each of 3, 5 and 7 the same choice $(U,f(U))=(0,1)$ avoids all zeros.
At any higher prime dividing a cost coefficient, choose a point avoiding
at most eight proper lines. Freeze these finitely many tests, with
$4\mid f(U)$, as in the [twelve-count sieve](chan-pak-twelve-count-sieve.md#2-padding-the-forbidden-sets).
At each remaining odd prime every address has at most eight forbidden
cost values. Pad the list to exactly eight and apply that sieve with
dimension eight instead of twelve. The same estimate sums the
squarefree errors exponentially far and the fixed cutoff primes have
positive joint mass. The heights are odd. This proves the claim without
drawing any primality conclusion.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_localized_nim.py`.
