# Full ternary cancellation with a clean wall and growing entrance depth

**PROVED for synthetic integer data.** The first-failure wall,
even combined with unbounded entrance depth and the two residue
classes of odd primes above three, does not by itself prohibit
full ternary cancellation. We construct the following examples.

Fix \(0<\beta<\alpha<1\) and integers \(K,d\ge1\).
There are arbitrarily large \(N\) and lists of positive integer
half-gaps \(g_0,\ldots,g_N\) with labels
\(q_0=3,\ q_{i+1}=q_i+2g_i\) such that

1. The labels start \(3,5,7,11,19\) and all after three are
   coprime to six. With \(A_t=D^tg\), \(Dx_i=|x_{i+1}-x_i|\),
   every \(A_t(0)\) for \(t<N\) is binary and \(A_N(0)=2\).
2. The last wall one is at \(s=N-4\). The larger-parent path
   has heights \(6,4,3,2\), dropping at \(1,u,s+1\), with
   \(u\asymp N^\beta\). On columns from four onward,
   \(A_{u-1}\) takes only the values 1 and 4.
3. Put \(m=\lfloor N^\alpha\rfloor\). There are \(K\) disjoint
   intervals of \(8m\) top half-gaps after column four with starts
   \(x_v\). At all \(Kd\) starts \(x_v+e\), \(0\le e<d\),
   read columns of \(6m\) consecutive values. Include the constant
   word as an extra column in every independence assertion.
   The **folded** columns are independent modulo two and over
   the reals at every \(0\le t<m\). The **ordinary signed**
   columns \((S-1)^tg\) are independent modulo three at every
   such \(t\), where \(S\) is forward shift.
   Yet the folded columns are constant modulo three from
   \(u-1\) through \(m-1\), so the net corrections at each of
   those dates also have full ternary rank modulo constants.

One may take \(0<\beta<21/40<7/12<\alpha\) to meet the
exponent bounds of the [prime branch](gilbreath-three-decreases.md)
and the scales of the [simultaneous rank test](gilbreath-ternary-phase-rank.md).
This strengthens the [single-four model](gilbreath-six-pascal-entrance.md)
in the rank and residue directions, and lets the entrance grow
in contrast to the [bounded wheel example](gilbreath-clean-wall-full-rank.md).
There are substantial losses. The gaps in the construction below
can be very large. The labels skip the prime 13 and we impose no
wheel beyond six. The case of actual consecutive primes remains
**OPEN**.

## 1. The shape of the strip

Take \(u\ge8\) a power of two. A fixed congruence on \(u\)
will be specified below. Choose \(b\) a large power of two
comparable to \(u^{1/\beta}\), and \(a\) a sufficiently large
fixed power-of-two multiple of \(b\). Thus \(2u\mid a\).
Put
\[
    n=a+4b+2,\quad s=u-1+n,\quad N=s+4.
\]
Use a binary vector \(V\) on \([0,n]\) with ones at
\[
             a,\quad a+4(b-1),\quad a+4b,\quad n
\]
and at \(K\) more positions \(a+4l_v\), \(1\le l_v<b-1\).
Their precise locations will serve the rank test.

Begin the gap list with \(1,1,2,4\). Append \(a\) copies of
6 except that the last entry of every \(u\)-block is alternately
5 and 7, starting with 5. Then append \(u-1\) sixes and one 2.
The label after the first four gaps is 19, hence one modulo
three. The exceptional 5 and 7 switch this class to two and
back. The final 2 switches it to two. Thus the prefix has
the required labels.

At row \(u-1\) require
\[
          A_{u-1}=(0,1,2,2,\ 1+3V).                         \tag{1}
\]
Everything through the first 4 already agrees. Indeed on the
first \(a\) windows after the initial four gaps, each window of
\(u\) gaps has a single 5 or 7 in a sea of sixes. Its first
differences are binary and the final parity is one because
all binomial coefficients of order \(u-1\) are odd. The next
window \(6^{u-1},2\) gives an actual four, coming from a six
with a payment of two at the first step and no more payments.
At the left, row one begins \(0,1,2,2\), alternating with
\(1,1,0,2\) under a zero input in column four through row
\(u-1\). Indeed the first \(u-1\) gaps after the initial four
are all sixes. Every earlier wall read is binary.

## 2. The first-failure wall at the other end

For \(j\ge1\) the suffix from column four in row \(u-1+j\)
equals \(3\Delta^j V\), using the binary operator
\(\Delta=1+S\). To advance the first four entries \(w\) one
row with input \(z\), take the four adjacent absolute differences
of \((w,z)\).

The input 1 at \(j=0\) gives \(1101\), displaying the four
entries as digits. Zero inputs then give the cycle
\(1101,0111,1001,1011\). At \(j=4\) the state is \(1011\).
Until \(j=n-1\) the drivers \(3(\Delta^j V)_0\) come in
aligned blocks of four with a final two-place fragment.
Indeed, with \(A=a/4\), \(H=A+b\), \(v_i=V_{4i}\),
the driver on block \(r\) is \(3(\Delta^r v)_0\) by Lucas.
The exceptional last bit has no effect yet.

The complete blocks starting at \(j=4\) preserve the two
states in the first column below if the input is zero, and
exchange them if it is three. All intermediate walls are safe.

| Start | Input | Four successive states |
|---|---|---|
|1011|0|1101, 0111, 1001, 1011|
|1011|3|1102, 0121, 1112, 0011|
|0011|0|0101, 1111, 0001, 0011|
|0011|3|0102, 1121, 0112, 1011|

The number of exchanges through block \(H-1\) has parity
\[
       \sum_{r=0}^{H-1}(\Delta^r v)_0
          =\sum_l \binom H{l+1} v_l=1\pmod2 .
\]
Here \(v_0=0\), so including block zero causes no change.
Only \(l=H-1\) contributes, since \(H=A+b\) has exactly
two set bits and the support starts at \(A>b\).
At \(r=H\), the two bits \(v_A=v_H=1\) cancel in
\((\Delta^H v)_0\). Two zero inputs from \(0011\) give
\(1111\). Finally \(V_n=1\) changes the last driver to three.
Thus row \(s\) is precisely \(1,1,1,1,3\). The next three
wall entries are zero and the fourth is two.

## 3. Which four actually wins?

Having the right final parity would not by itself identify the
original six. Here is a useful deterministic ancestry bound.
For a binary word \(w_0,\ldots,w_B\) beginning with one, let
\(P>B\) be a power of two. Pad by zeros on the left. In
coordinates measured by the **right endpoint** of each cone,
the rule is
\[
              z_{t+1}(i)=z_t(i)+z_t(i-1)\pmod2 .
\]
Every live cell has exactly one live parent. On \(0\le i\le B\)
the entire vector repeats after \(P\) steps since
\((1+S^{-1})^P=1+S^{-P}\) on the zero-padded sequence.

Following a live site of positive index back one full period
strictly decreases its index. Otherwise it would have stayed
at that site, with its left neighbor dead throughout the period.
The neighbor's first \(i\) readings recover all input bits
through index \(i-1\) by triangular Pascal inversion, contradicting
\(w_0=1\). This works at any starting phase since site zero
stays one. Hence after at most \((|\operatorname{supp}w|-1)P\)
steps **all** lives in these positions descend from the initial
one at zero. Each period strictly descends in the same set of
live positions until it reaches zero.

Apply this to \(w=V_{a},\ldots,V_n\) with \(B=4b+2\) and
\(P=8b\). Choose \(a\ge(K+3)P\). The apex at time \(n\)
is live by §2 and the finite left padding is exactly sufficient.
Thus its ancestor is \(V_a\). Across the first fold of (1)
this bit denotes a four compared to a one, and thereafter
each live child is a three against zero. Section 1 supplies
the direct six. Section 2 supplies the last drop into two.

## 4. Inverting the right edge while keeping labels coprime to six

We give details of the only finite control required for the proof.
After the initial four has been built, read the rightmost values
on the rows just above it in reverse order as
\(h_1,\ldots,h_{u-1}\), ending with the most recent top gap.
Initially these are \(4,\ldots,4,2\). To append a desired reading
\(y=1+3V_{a+j}\) in (1), use
\[
     h'_0=y,\qquad h'_i=h_i+\sigma_i h'_{i-1}
                      \quad(1\le i<u).                         \tag{2}
\]
The new gap is \(h'_{u-1}\). For nonnegative values this realizes
the required absolute differences exactly. The next label is
\(q'=q+2h'_{u-1}\). All signs will be positive except those
specified below. An isolated minus at index \(i\) changes the
new gap relative to all pluses by \(-2h'_{i-1}\) when higher
indices use pluses.

### Reservoir of positive values

Begin with a fixed number \(T\) of steps, all having \(y=1\).
The internal marks will be much later. Use a single minus at
index 2 on steps 3 and 6 and at index 3 on step 5. All values
stay positive, as is already seen on the first three registers
through step six. After that the entries at each fixed register
\(i\le7\) grow as \(t^i/i!\) by repeated summation, for \(u>8\).
Choose \(T\) a sufficiently large fixed integer so that
\[
     h_1\ge 4C_1,\quad h_i\ge C_i h_{i-1}\ (2\le i\le7),
                   \qquad C_i=16^{8-i}.
\]
From then on allow at most one minus at each of these indices
in any three successive steps and keep index 1 positive.
These inequalities hold at the ends of every three-step block.
Within a block each register stays between \(3/4\) and \(5/4\)
of its initial value. This follows in increasing index order
since each change is bounded by \(5/4\) times the initial value
of the preceding register, and \(h_1\) grows by at most 12.
Over the block register \(i\ge2\) gains at least
\((2\cdot3/4-5/4)h_{i-1}=h_{i-1}/4\) and at most
\(15h_{i-1}/4\). The ratio \(C_{i-1}/C_i=16\) suffices for
the induction, using the bound 12 at the first register.
All subsequent registers use only pluses. This proves positivity
including on incomplete final blocks.

### The initial residues

Take \(u\equiv8\bmod 3^l\) with \(3^l>T+10\).
There are arbitrarily large dyadic \(u\) here by periodicity
of powers of two modulo \(3^l\). During the initial \(T\) steps
the new gaps modulo three agree with those for \(u=8\).
Indeed from register 4 onward the update is ordinary summation.
At each time \(t\), ignoring the last initial value 2 by replacing
it with 4, the register values as a function of index \(i\ge4\)
are an integer-valued polynomial of degree at most \(t\).
This follows by summing the previous values in \(i\) and adding
the current register 3. Its Newton expansion modulo three has
period \(3^l\) by Lucas. The correction at the final register
is always \(-2\), since it is never used as an input farther
to the right. This proves the agreement.

At \(u=8\), starting with label residue two, direct iteration
of (2) gives the following residues through step 18.
\[
         2,1,2,1,2,2,1,1,2,\quad
         2,1,2,1,2,2,1,1,2 .
\]
The entire state of the seven registers and the label agrees
modulo three at steps 9 and 18, with only pluses afterwards.
Thus none of these initial labels is divisible by three.

### A finite choice of signs for all later steps

Store \(h_1,\ldots,h_4\bmod3\) and the preceding two exceptional
indices from \(\{0,2,3,4,5\}\), where 0 indicates no minus
among registers 2 through 5. For each step choose 0 or one
index 2 through 5 absent from the previous two choices.
The new register residues are computed by (2) with
\(h'_0=1\bmod3\), which holds for either value of \(y\).
Label each transition by the residue of the change in \(h'_5\)
relative to using all pluses. This label does not require knowing
\(h_5\). Ignore a nonzero index if it would have zero effect
modulo three.

**FINITE-EXACT.** Of \(3^4\cdot5^2\) possible states, first
remove repeated nonzero indices and then repeatedly remove
states without two distinct transition labels into the remaining
set. Exactly 1,281 states survive. All the initial states at
steps 9 through 18 described above survive. The checker below
reconstructs this set from scratch. Since the change in \(h'_5\)
propagates unchanged through subsequent pluses, there are always
at least two possible new gaps modulo three. At most one is
forbidden by \(q'\ne0\bmod3\). This proves perpetual extension.

We also need occasional freedom to choose **either** nonzero
label. At a designated step allow a further minus at register 6
or 7, separated by at least three steps from any previous such
use. This has no effect on the finite control. If the choices
of \(h'_5\) omit just one residue, the additional choice of
negation at 6 covers every residue unless the missing one is
zero. In that case the set is \(\{1,-1\}\). The choice at 7
then covers the missing value unless \(h_6=0\bmod3\), by
negating \(h_6+h'_5\) instead of adding it. In this last case
take an ordinary admissible step. It makes \(h'_6\ne0\bmod3\),
so on the very next step we have all three options. Thus
**one of two consecutive sites** offers both legal prime-class
labels, with no expenditure of the extra minus on the first
site if it was blocked.

## 5. The same columns have both ranks

Choose the \(K\) internal marks at \(a+4l_v\) a distance
at least \(20m\) apart and from the ends of the right extension,
possible since \(m=o(b)\). Put their positions in row \(u-1\)
at relative offsets \(3m+vd\) in the \(K\) windows, numbering
\(v=0,\ldots,K-1\). The resulting starts are \(x_v\).
At row \(m\) the isolated pulses have distinct rightmost
positions after shifts \(e\), since the rightmost bit stays put
under forward adjacent XOR. A common zero to the right and
triangularity at these endpoints prove independence with the
constant over the binary field. Earlier constant combinations
would die at row \(m\) on this central test interval, so the
claim holds at all earlier dates too. An odd minor gives the
real statement. The extra inputs needed here stay inside the
\(8m\) windows.

For the ternary claim impose one condition per nonzero coefficient
vector in \(\mathbb F_3^{Kd}\). Consider its combination of the
signed columns at date \(m\). If \(z\) is the rightmost start
with nonzero coefficient, the newest input used at local position
\(i\) is \(g_{z+i+m}\). Its coefficient is nonzero and every
other input is earlier. Require the reading at \(i\) to differ
from the reading at zero. For each possible \(z\), reserve
disjoint pairs \(i,i+1\) in \([2m,3m]\) for these finitely
many tests, spacing the corresponding new gap positions at least
four apart between tests. Different windows are already well
separated, and the finitely many shifts within a window pose
no obstruction as \(m\) grows. Process in increasing gap order.
At whichever member of a pair offers both admissible new labels
by §4, at least one choice enforces the required inequality.
Both choices extend indefinitely. Consequently the signed columns
at \(m\) are independent modulo constants, and the same central
test implies independence at every earlier date. This proves
the net correction claim by (1).

## Scope and replay

The growing-depth wall and rank tests can therefore coexist
even when the original winning six, the first small prime labels
and every position of the earlier wall are retained. A proof
for the primes needs further restrictions, for example on the
size of the true gaps or on the requirement that no intervening
prime be skipped.

Run the [checker](../04-computation/experiments/gilbreath_growing_wall_rank.py)
with and without optimization.

    python3 -B 04-computation/experiments/gilbreath_growing_wall_rank.py
    python3 -OB 04-computation/experiments/gilbreath_growing_wall_rank.py

**FINITE-EXACT.** The checker verifies the finite control,
the initial residue cycle and the four-step wall updates. It
traces all 2,046 binary words starting with one of lengths two
through eleven through the takeover bound. It also reconstructs
three complete triangles at the reference depth eight, checking
positivity directly at this small depth. The last uses two
isolated interior marks and additional sign choices at extension
steps 40 and 97. It verifies independence with the constant on
two length-30 windows for dates zero through eight in the two
fields, using the actual folds for the binary test. These small
checks do not replace the large-depth positivity argument.
