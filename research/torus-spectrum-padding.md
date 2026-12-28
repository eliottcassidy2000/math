# A stable obstruction under arbitrary long tagged padding

**PROVED with FINITE-EXACT inputs.** Use exactly the language and
attachment of the [fixed-register spectrum](torus-fixed-spectrum.md).
Put $R=2^{260}$, $G=65^{38}$, and use $F,P,Q$ for the original
body at $b_0,V$. For every integer $s\ge46$ put
$$
 V_s=2^s(V-13G)+13G,\qquad b_s=b_0+V_s-V .
$$
Then the entire first-register spectrum with free register $V_s$
and $|b'-b_s|\le R$ is
$$
             b_s+26\cdot65^{37}\{-16,-15,\ldots,14\}.
$$
In particular translating the missing register by $V_s-V$
leaves the minimum error exactly $65^8$ at every such scale.
The exterior may be chosen anew at each scale.

**OPEN.** There is no primality assertion for the padded joins.
The only instance here using the original prime pair is the
unshifted theorem. This transfer changes $V$ between scales and
fixes it within each scale.

## Upper inclusion

On an arbitrary candidate write $F',G',P',Q',E'$ for its
two-cover, ordinary and selector data. With
$M=\lfloor(V-b_0+R)/20\rfloor$, one has
$$
 G'\le F'-P'\le M .
$$
Indeed $P'-E'\le Q'+G'$ by separating the empty first part.
Hence $V_s-b'\ge49(F'-P')-29G'\ge20(F'-P')$.

Let $A$ be the maximal initial run of fully tagged letters and
$Y$ the remainder. Then $F'-P'=g_A(f_Y-P_Y)$.
If nonempty, $Y$ starts with a letter of $f$ at most 976,
having at least one start outside the tags in the ordered
two-covers. Such a start always exists since the second path
can be that single vertex. Thus
$f_Y-P_Y\ge f_Y/976$ by the product rule, also true for empty
$Y$. It follows that
$$
 \frac{f_A}{g_A}\ge\frac{F'}{976 M}
 \ge 2^s\frac{V-13G}{62\cdot976 M}>2^{s-11}.
$$
For every letter $2^{4v_2(f)}\ge(f/g)^3$. Thus
$v_2(f_A)>3(s-11)/4\ge26.25$ and $Q'=f_A Q_Y$.
Consequently $13G'\equiv V_s\equiv13G\bmod2^{27}$.

There is exactly one integer $\le M$ of the form
$5^i19^j23^k65^l$ in that class, namely $G$.
The [finite check](../04-computation/experiments/torus_spectrum_padding.py)
pairs the 22,627 products of the first two bases and 8,245
of the last two by complementary residues modulo $2^{27}$,
retaining only products bounded by $M$. At 26 bits a second
candidate $5^{66}19^2 23^{40}$ survives. Hence $G'=G$.
The only possible factors are now singletons and 38 cores of
ordinary factor 65. Therefore $F'=2^s F$ because their quotient
is a power of two, $49F'<V_s\le62F'$, and $2^s F$ itself is in
this interval by the construction below. This gives $Q'=2^s Q$.

## Removing the forced prefix

Since $Q\equiv18\bmod61$, no fully tagged 65 core can occur
in $A$. Thus $A$ consists of $\ell$ tagged singletons.
When $\ell\le s$ set $d=s-\ell$. Then $f_Y=2^d F$,
$Q_Y=2^d Q$, $g_Y=G$ and $V_Y=2^d(V-13G)+13G$.
If $d>0$, its first letter cannot be an untagged singleton,
since $Q_Y$ is even and following ordinary factors are odd.

Suppose $Y$ starts with an ordinary-65 letter.
The bound $f_Y\le976M$ gives $0\le d\le10$.
The first letter's $Q$ residue is
$2^d Q(G/65)^{-1}\bmod976$. The only available triples
$(d,P_{\rm first},Q_{\rm first})$ are
$$
 (0,209,702),\quad (0,272,702),\quad(1,435,428),\quad (4,613,496).
$$
All four fail the real interval test. Indeed for a tagged
singleton $S$, the attachment formulas give
$$
 V_{SY}=2V_Y-13g_Y,\qquad
 (V-b)_{SY}=(V-b)_Y-13T_{*,Y},\qquad T_{*,SY}=0.
$$
Hence $b_Y$ is within $R+13G$ of $b_0+V_Y-V$.
The [defect estimate](torus-fixed-spectrum.md#real-pruning-without-choosing-any-residue-class)
allows total slack $R+10^6G$ for that center against the predicted
slope times $V_Y$, including the additional $13G$ since $Y$ has
at most 674 letters. For each triple the interval
$V_Y[P_{\rm first},P_{\rm first}+65]/976$ misses this enlarged
interval strictly.

Thus either $\ell>s$, or $\ell=s$ and the remainder starts
with a singleton. In the latter case $Q$ is even and that
singleton would be tagged, contradicting maximality.
After removing $s$ tagged singletons the body therefore starts
tagged, with $T_*=0$. Its free register is $V$ and its first
register differs from $b_0$ by precisely $b'-b_s$.
Apply the unshifted theorem.

## Lower inclusion

Every one of the original 31 values has a realization beginning
with a tagged singleton. Prepending $s$ more of them gives exactly
the translation in the statement by the same formulas.
For the arithmetic checks run
`python3 -B 04-computation/experiments/torus_spectrum_padding.py`
and compare the [output](../04-computation/experiments/torus_spectrum_padding.txt).
