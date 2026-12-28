# Recovering the deletion register when the seed changes

**PROVED with FINITE-EXACT inputs.** In the
[359-digit test](torus-curved-prefix.md#8-exact-zeros-and-a-sharp-one-unit-miss)
fix only the right free register $V$. As there, $b_0$ is the exact hit,
$b_1=b_0-2K65^8$ the missing reading, $K=189\cdot1597^2$.
The [exact local spectrum](torus-fixed-spectrum.md) frees the whole
body with a fixed seed. Here we free the seed, retaining an initial
run of at least 76 singletons in the **body**, with all tags free.

Take **any rooted tournament** as seed, with deletion reading
$$
                  g_0<169418071724914579 .
$$
Use any word over the six types in the spectrum theorem subject to
that singleton condition, and append its converse as in
[the paired attachment](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments).
There is no restriction on the order of the seed, its other three
readings or the length of the remaining word. No pairing is required.
For a primitive output $(b',V)$ we have
$$
 \boxed{\quad |b'-b_0|\le 2^{260}\quad\Longrightarrow\quad
                   b'\equiv b_0\pmod{65^{23}}.\quad}
$$
Thus whenever $e=(b'-b_1)/(2K)$ is integral in this window,
$$
                  e/65^8\equiv1\pmod{65^{15}} .
$$
The minimum absolute error for this whole class is exactly $65^8$.
Indeed the original point is primitive and realizes equality.
Outside the window the distance from $b_1$ is greater than $2K65^8$.
Also $b_1$ itself is primitive. By the
[left return test](torus-left-pin.md), even changing all the
left swaps and their number at the original left seed cannot give
the smaller prime in this class. The same obstruction applies to a
common zero in the paired construction.

**OPEN.** The size cutoff comes from a necessary modular test. At
the cutoff equality passes that test alone. Larger deletions,
shorter singleton runs with a changed seed, new types and other
join constructions remain possible.

## Recover a hidden integer from a real interval

Use $F,L,P,Q,S,E$ for the two-cover factor, ordinary factor, and
$P,Q_*,S_*,E_*$ of any **prefix** of the body. The residual rooted
board is the seed with the converse of the remaining suffix already
attached. Write its ordinary, ending, free and deletion registers as
$h,\eta,u,z$. The [rooted identity](torus-return-heights.md#2-what-a-rooted-extension-must-remember)
gives exactly
$$
 b'=Lh+Pu-S\eta-Ez,\qquad V=F(u-z)+(L+Q)z,\qquad W=Lz.
$$
Here $W$ is the deletion register of the final board. We have
$h\le u$, $\eta\le z$, and $u\ge z$ by the cover interpretation.
Equality $u=z$ holds precisely at a sink. The covers with singleton
second path give $z$, and any outneighbor allows a second path of
length two in vertices with a spanning path on the rest.

We may assume the seed has free reading strictly above deletion.
Otherwise its four readings are all $g_0$ and primitivity forces
$g_0=1$. A trailing run of fully tagged letters keeps the mark a
sink. Its product divides both final coordinates, so this run consists
of singletons and leaves all four readings unchanged. Discard it
and absorb the last non-fully-tagged letter into the seed. Its
deletion is at most 65 and the mark now has an outneighbor.
If there is no such letter then $V=1$. If the absorption consumes
any of the initial 76 positions the entire effective word used only
singletons, at most 76 of them, giving $V\le2^{76}$.
Both cases contradict the 671-bit $V$.

The whole product of two-cover factors is therefore at most $V$.
Each letter with factors $(r,m)$ satisfies $r^8\le m^5$ and
$m\le16r$. Thus with $M=2^{76}$,
$$
 W<2^{58}(V/M)^{5/8}<2^{431}.
$$
Put $\mathcal D=P-E-PQ/F$. Its
[concatenation formula](torus-curved-prefix.md#a-two-factor-bound-for-the-offset)
gives $|\mathcal D|/L\le 50$ times the prefix length, by bounding
the two cross terms by two after normalization and each letter by
$3m/r\le48$. There are at most 670 letters. From
$$
 b'-PV/F=Lh-S\eta+z(\mathcal D-PL/F)
$$
and $u\le V/F+z$, $S\le L$ we get
$$
 -2^{25}W\le b'-PV/F\le LV/F+2^{25}W .                      \tag{1}
$$

For the first 76 singletons $F=M$, $L=1$. The remainder of
$Mb_0$ modulo $V$ has distance greater than $M(2^{260}+2^{456})$
from both endpoints $0,V$. Hence (1) determines $P$ exactly.
Reversing its complementary bits gives the second selector. We obtain
$$
 P=\lfloor Mb_0/V\rfloor,\quad Q=38381833163542431939262,\quad
 W\equiv V/(1+Q)\equiv25537961282253225700237\pmod M .
$$

## From the deletion residue to a forced prefix

Let $w,u_1,v_1,x$ count the ordinary factors $65,23,19,5$
respectively. Pool the two 23 types using their smaller bound.
The following tests are necessary:
$$
 M976^w272^{u_1}256^{v_1}32^x\le V,\qquad
 W=g_0\,65^w23^{u_1}19^{v_1}5^x.
$$
For each tuple the right product after $g_0$ is odd. Solve for
the least positive $g_0$ modulo $M$ using the recovered class.
All larger representatives exceed the cutoff.

**FINITE-EXACT.** Among 1,791,327 tuples, the smallest representative
giving $W\ne13\cdot65^{38}$ is the cutoff itself, at $(1,1,20,78)$.
Below it there are 76 tuples, all with
$$
 W=13\cdot65^{38},\quad u_1=v_1=0,\quad w\ge24 .
$$

Extend the prefix up to and including its 24th ordinary-65 letter.
For a trial factor $(r,m)$ with readings $(t,y)$, retain enough
volume to complete some surviving tuple, and put $z'=W/(Lr)$.
The next $Q$ is $Qr+Fy$. The free register forces
$$
 y\equiv\frac{V-z'(Lr+Qr)}{F}\,(z')^{-1}\pmod m.
$$
The quotient is integral by the preceding prefix equation and
$z'$ is a unit since only 5 and 13 divide $W$. At most one $y$
is possible since $0\le y<m$. Try all compatible $t$ from the
[endpoint table](torus-fixed-spectrum.md#alphabet-and-exact-filter).
Update $(F,L,P)$ to $(Fm,Lr,Pm+Lt)$ and retain (1) with the extra
$2^{260}$ slack around $b_0$. Every physical output in the window
passes. The procedure terminates since $F$ at least doubles.

**FINITE-EXACT.** The 48 surviving projected prefixes have identical
$(F,L,P,Q)$, with $L=65^{24}$, no ordinary-5 letters and
$Fb_0-PV\equiv0\bmod65^{23}$. The unexamined remainder can now be
treated as an arbitrary rooted board with $z=W/L=13\cdot65^{14}$.
Indeed $65^{23}\mid S$ since only the last factor can be absent,
and $65^{22}\mid\mathcal D$ in the ring with denominators prime
to 65 by the two-factor bound. Thus every term of
$Lh-S\eta+z(\mathcal D-PL/F)$ vanishes modulo $65^{23}$.
Since $F$ is a unit this proves the assertion.

The real interval first forced the binary prefix. It then forced
enough nonbinary factors to recover the offending quotient digit,
without reconstructing the internal $E$ choices or the last part
of the seed. The positive control is the actual $b_0$ and the
strict-endpoint control is $b_1$.

Run `python3 -B 04-computation/experiments/torus_seed_pin.py`
and compare the [output](../04-computation/experiments/torus_seed_pin.txt).
The [replay](../04-computation/experiments/torus_seed_pin.py)
derives the instance and endpoint table from the spectrum checker.
