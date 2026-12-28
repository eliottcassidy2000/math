# All 65 digits at a common integer free register

**PROVED with FINITE-EXACT inputs.** At a single tagged site with
ordinary factor 65 there are 65 physical choices sharing both factors
and the complementary-end reading, with one tagged-start reading
in **each** residue modulo 65. Concatenation allows independently
prescribed residues modulo $5^d$ and $13^d$ on the same word.
This enlarges the [binary construction](torus-saturated-errors.md),
whose two projections already determine one another.

**OPEN.** The physical words need not achieve the desired integer
reading even if all residues are available. In particular the choice
of one representative per residue can leave no freedom to adjust its
integer quotient.

Use $(g,f,P,Q)$ in the notation of the
[ordinal selector](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md),
writing $Q$ for $Q_*$. Thus $g,f$ multiply and
$$
 P_{AB}=P_Af_B+g_AP_B,\qquad Q_{AB}=Q_Ag_B+f_AQ_B.
$$
Write $G=65$, $U_s(x)$ for a transitive word of $s$ singletons
with complementary bits read low first. Then $g=1$, $f=2^s$,
$P=2^s-1-\operatorname{rev}_s(x)$ and $Q=x$.

The [two realizations per digit](torus-neutral-digits.md)
use longer letters to supply one independent integer correction at
each site. For a given odd target, five tests count the exact hits
within that family, including the case of an empty fiber.

## An elementary construction

Let $C^+$ be the fully tagged 65 core of the selector, with
$(G,976,911,0)$. Set $A=U_{12}(976)$ and $B=U_{12}(65)$.
The move $C^+B\longrightarrow AC^+$ preserves $Q=65\cdot976$
as well as the two factors. As $2^{12}\equiv976\equiv1\bmod65$,
it adds $-\operatorname{rev}_{12}(976)=-188\equiv7\bmod65$
to $P$. Each word
$$
                    A^i C^+ B^{64-i},\qquad 0\le i\le64,
$$
therefore has the same $g,f,Q$, and $P\equiv1+7i\bmod65$.
Here the letter moves through 768 singleton positions. The following
smaller construction needs only 114.

## Compact alphabet

Take the two 65 cores of the selector and their converses, with
outmasks before taking converses given by
$$
 (2,20,9,35,77,23,47),\qquad(2,20,33,7,45,75,31).
$$
Use arbitrary tags. The four cores retain the certified
$(g,f)=(65,976)$. To get the two required endpoint readings,
record the incidence vector of starts of nonempty second parts in
ordered two-covers. Its scalar product with the tag vector is $P_C$.
On the converse use its scalar product with the complementary tag
vector for $Q_C$. Reversing the paths and exchanging the two parts
justifies the latter rule. These measurements need no node totals.

Take
$$
 N=114,\qquad Q_0=6226859080225318103449853042817627884 .
$$
Look for words $U_i(x) C U_{N-i}(y)$ with $Q=Q_0$. The first $i$
bits recover $x$ uniquely. Precisely,
$$
 0\le x<2^i,\qquad Gx\equiv Q_0\pmod{2^i},\qquad
 976 y+Q_C=(Q_0-Gx)/2^i .
$$
Use only $0\le y<2^{N-i}$. The last division is unambiguous because
$0\le Q_C\le911$. For each available $P_C$ compute
$$
 P=(976P_{U_i(x)}+P_C)2^{N-i}+G P_{U_{N-i}(y)}.
$$

**FINITE-EXACT.** The $4\cdot128$ marked cores give 224 distinct
$(P_C,Q_C)$ pairs. For $0\le i\le114$, the division leaves 83
descriptions after identifying equal core pairs at each position.
Their residues $P\bmod65$ fill every class. Increasing $Q_0$ by one
leaves only 20 classes. Thus these are particular physical choices
of a common second coordinate. The result is not asserted at every
value of that coordinate. Select one letter $D_j$ with each residue
$j$. They have common factors $G$, $976\cdot2^{114}$ and reading
$Q_0$.

One way to find $Q_0$ is to chain moves
$C_x U_l(v)\longrightarrow U_l(u)C_y$ where the subscripts denote
the cores' complementary readings. Impose $Gu+2^l y=x+976v$.
At the new cut $i+l$, the normalized $P/2^N$ modulo 65 depends
only on the prefix and the new core. The remainder vanishes there.
Keep a set of reached residues along each chain and prefer moves
that increase its size. The replay uses only the final division
test, independent of the search.

## An optional wrapper

To keep both boundary readings constant, one may put one fixed
singleton at either end. For use with the
[nested exterior](torus-changing-tail.md) there is also the choice
$$
         D'_j=U_8(212) D_j U_{23}(4205917).
$$
Its first singleton is tagged and its last is untagged, so
$S_*=T_*=0$. Its new $P\bmod65$ is an invertible affine function
of $j$. Its common $g,f,Q$ are
$$
 G,\qquad f'=976\cdot2^{145},\qquad
 Q'=21825792319529368814057348099337782935804125652 .
$$
With $L=999424$ and $R=30420$ the following checks explain the pads.
$$
\begin{aligned}
 (f',Q')&\equiv(G,0)\pmod{37},\\
 (f',Q')&\equiv(0,R)\pmod{256},\\
 (L-G)Q'&\equiv R(f'-G)\pmod{1597}.
\end{aligned}
$$
For instance, choose the initial eight bits to give $Q'/G\equiv
R/G\bmod256$, then make the total singleton count $1\bmod36$
for the condition on $f'$. The final mask is obtained by two linear
congruences modulo $37,1597$, with its high bit one.

One may insert any positive number of these padded letters after
the raw $W$ and before the wrapped run when forming the nested
exterior parameters. Modulo 37 each acts as the identity on
$Q/g$. Modulo $2^{20}$ the reading of $Q/g$ after prepending
$W$ is unchanged as $2^{12}\mid f_W$ and the padded letter and
wrapped letter agree in this reading modulo 256, with both two-cover
factors divisible by 256. Finally set
$Z(U)=(L-G)V_U+13(G+R-L)g_U$. The attachment formula gives
$$
 Z(D'_j U)-f' Z(U)=13\big((L-G)Q'-R(f'-G)\big)g_U .
$$
Thus the needed nonvanishing at 1597 passes to the tail of the
padded run. These identities concern local compatibility. The
inserted factors must be included when calculating the sizes, the
mesh and the initial choice of $V$.

## Full support at fixed V

Use any one of the three alphabets above with common $f_0$ coprime
to 65, choosing one letter per residue. Fix an outside prefix $A$
with $\gcd(g_A f_A,65)=1$. Write $B=A D_{j_0}\cdots D_{j_{d-1}}$
and use the [29-seed attachment](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments)
on $BU$. Suppose $65^d\mid g_U,T_{*,U}$, as when $U$ begins
with a tagged singleton and contains at least $d$ remaining factors
65. Allow later changes that keep $g_U,f_U,Q_U$ and these divisibility
conditions. All choices have one common **integer** $V$. If it is
coprime to 65, their physical readings $b'$ have full support
modulo $65^d$.

Indeed the two exact formulas are
$$
\begin{aligned}
 V&=f_B V_U+13(g_B+Q_B-f_B)g_U,\\
 b'&=g_B b'_U+P_B V_U-13(E_B g_U+S_{*,B}(g_U-T_{*,U})).
\end{aligned}
$$
Since $G^d\mid g_B$, we obtain
$$
 b'/V\equiv \frac{P_A}{f_A}
       +\frac{g_A}{f_A}
          \sum_{i=0}^{d-1}\frac{G^i P_{D_{j_i}}}{f_0^{i+1}}
                         \pmod{65^d}.
$$
Each new digit at level $i$ adjusts the lift from $65^i$ to
$65^{i+1}$ by a unit times $P_{D_{j_i}}$ in units of $65^i$.
Thus there is exactly one selected digit string per pair of
desired residues modulo $5^d$ and $13^d$. The same proof gives
all classes for $e=(b'-b)/(2M)$ when $M$ is coprime to 65
and the later choices can impose $b'\equiv b\bmod 2M$ for
every string.

If the prefix already contains $s$ binary switches, so
$g_A=65^s g_0$ with $g_0$ a unit, the conclusion is instead
**all lifts of the prefix class** modulo $65^{s+d}$, provided
$65^{s+d}\mid g_U,T_{*,U}$. This follows by factoring $65^s$
out of the variable sum. A nonunit multiplier matters even at
one digit. For instance multiplying all 65 digits by five leaves
only 13 residues modulo 65.

The [replay](../04-computation/experiments/torus_full_digits.py)
checks the incidence certificate, a nearby failure, both padding
congruences and full two-digit coverage. Run
`python3 -B 04-computation/experiments/torus_full_digits.py`
and compare the [output](../04-computation/experiments/torus_full_digits.txt).
