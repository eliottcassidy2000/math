# A rotating predecessor at a unit step

All indices are centered: \(F(x)=(x^3-x)/6\), so \(F(1)=0\) and positive tetrahedral rows start at \(x=2\). A marked singleton is one specified occurrence of \(F(w)\) on both sides. Its numerical value is distinct from its role as the fifth row outside the two pairs. We allow repeated positive rows. [Original three phases](../marked_simplex_rotation_20261203/ROTATION.md)

## What can be kept at height 5988?

The phase \((3,11,19,23;25)\) gives the positive five-to-five edit
\[
             (3,11,19,23;25)\longrightarrow(14,14,14,23;25).
\]
Indeed \(4+220+1140+1=3\cdot455\). This keeps 23 and 25. If exactly four indices must change, from this same phase one may use \((2,7,7,27;25)\). If shorter diagrams are allowed, the phase \((6,8,18,24;25)\) merges its two short rows by \(35+84+1=120\), keeping 18, 24 and 25, and freeing a slot for a second unit step. [All five possible successors and exact affine identities](UNIT.md)

**FINITE-EXACT.** The maximal consecutive interval around 5988 having a path of five positive rows with index 25 fixed is **5864 through 6062**. Even allowing zero padding, neither outside neighbor works with this mark. The minimum possible worst single-index displacement along the whole path is 11, and remains 11 when the displayed \((3,11,19)\to(14,14,14)\) transition is prescribed. With both indices 23 and 25 required, the corresponding maximal interval is **5988 through 5990**. Indeed subtract the fixed rows. For one mark the four-row residual interval is \([3264,3462]\); for two marks the three-row interval is \([1364,1366]\). Enumerate all sorted tuples up to the first absent residual on either side. For the displacement, propagate the smallest attainable maximum radius at each tuple, by minimizing over previous tuples. Matching two sorted lists in order minimizes the maximum displacement, since every crossed pair can be uncrossed at no increase of that maximum. [Exact checker](center_check.py)

## Following the actual 23-preserving move to infinitely many heights

**PROVED.** An infinite family starts at the displayed edit and always keeps **two rows**, with the original singleton 25 available at every member. The input always has three distinct positive phases. Set \((A_0,B_0)=(17,33)\) and iterate
\[
 (A',B')=(89A+60B,132A+89B).
\]
Define
\[
 x=(A-11)/2,\quad z=(B+5)/2,\quad c=(x+11)/2,\quad u=11-c,\quad v=3c-z,\quad K=3c+v.
\]
For any fixed \(w\ge2\) the two diagrams
\[
             (x,11,z,K;w)\longrightarrow(x+11,14,z-5,K;w)
\]
differ in height by exactly one. At the first step after 5988, the parameters are \(x=1741,z=2593,c=876,v=35,K=2663\). As the sequence advances it is the *role* of the second preserved row that persists; its index is 23 at the initial member only.

To prove the gap, the equation \(11A^2-5B^2=-2266\) is preserved since \(89^2-55\cdot12^2=1\). The recurrence fixes \(A,B\bmod4\), both initially 1, so all indices are integral and \(u\equiv v\pmod2\). In
\[
 24(F(t+e)-F(t))=3e(2t+e)^2+e(e^2-4)
\]
use \(e=11\) on \(x\) and \(e=-5\) on \(z\). Their combined gain is constant by the norm equation; the remaining change \(F(14)-F(11)\) is fixed. Evaluating the initial member gives the unit gap.

The lower-center pair is \(c\pm u\), the upper-center pair \(3c\pm v\). They can rotate by \(R(u,v)=((-u-3v)/2,(u-v)/2)\). Initially positivity and distinctness are explicit. Thereafter \(A\ge3493\), and the norm inequality gives \(7/5<B/A<3/2\), hence \(0<v=(3A-2B+23)/4<c/4\). Both rotated first offsets have absolute value at most \((c-11+3c/4)/2<c-2\), and both rotated second offsets have absolute value less than \(c\). The two site windows remain disjoint since the low indices are below \(2c\) and the high ones exceed it. All three phase layouts are distinct: for \(|u|>3v>0\) their low absolute offsets have magnitudes \(|u|,(|u|+3v)/2,(|u|-3v)/2\), all different. Thus the norm rotation is available before every unit edit.

## A bounded-displacement family through another actual successor

**PROVED.** Let \(u\ge4\) be even, prime to 3, and \(u\equiv\pm1\pmod5\), for example \(u=30j+4\). Set
\[
              c=(2u^2+3)/5,\qquad v=(c-1)/3 .
\]
The source \((c-u,c+u,3c-v,3c+v;w)\) rotates integrally, and replacing its four indices by
\[
             (c-u-2,c+u-2,3c-v-1,3c+v+1)
\]
increases its height by one for every \(w\ge2\). The low pair loses \(2(c-1)^2+2u^2\) since \(F(t)-F(t-2)=(t-1)^2\); the upper pair gains \(3c(2v+1)\). Their difference is 1. At \(u=4,c=7\) this is the actual \((3,11,19,23)\to(1,9,18,24)\) edit, with one zero row. Every later member has four positive output rows. The displacement is at most two in every member.

Here \(c\equiv1\pmod6\), so both offsets are even. The invariant \(u^2+3v^2=(2c^2+11c-7)/6<(c-1)^2\) puts all rotated indices in the positive range, in two disjoint windows. Their three absolute first offsets are distinct unless \(u=v\), \(u=3v\) or a coordinate vanishes; the initial pair is \((4,2)\) and for every admitted \(u\ge14\) one has \(v>u>0\). Since \(c\) is quadratic in \(u\), the core height grows as \(u^6\). With \(w\) also free, this one family contributes at most \(O(X^{1/2})\) distinct starting heights through \(X\).

There is a finite exact explanation for using nonlinear parameter changes. Choose any of the three phases at 5988, any of the five possible target quadruples at 5989 and any bijection between their four indices, padding a vacant slot by 1. Let \(x_i\) be the source, \(e_i\) the four displacements. Try \(x_i+h_i t\) and \(x_i+e_i+h_i t\) while maintaining the 1-to-3 center ratio on the original source pairs. A nonconstant rational ray of positive diagrams requires a nonzero \(h\ge0\), up to reversal, and
\[
 h_3+h_4=3(h_1+h_2),\qquad
 \sum_i e_i(2x_i+e_i)h_i=0,\qquad \sum_i e_i h_i^2=0.
\]
These last equations cancel the linear and quadratic coefficients in the height gap. In all 264 labeled matchings the linear equations have rank two. Restricting the quadratic to the resulting plane gives a nonzero binary quadratic, whose rational zeros are decided by its discriminant and its direction at infinity. **None** has a nonzero zero with all four slopes nonnegative. Thus none of the actual five successors extends by such a constant-displacement affine ray, even with freely varying source offsets. The two nonlinear constructions above keep their displacements uniformly bounded. [Complete rational-direction check](center_check.py)

## Why a fixed singleton cannot rotate again at the next height

**PROVED.** Take any two positive pair centers \(c,d\), any nonidentity plane rotation of order three preserving \(Q(u,v)=cu^2+dv^2\), and a complete orbit of three offsets giving integral row indices \(c\pm u_i,d\pm v_i\). Then its four-row tetrahedral height is even. The centers and the rotation may be chosen anew at every height.

Indeed \(z_0+z_1+z_2=0\) for an order-three plane rotation. Integral row indices force each center and its offset to have the same fractional part, either zero or a half. Three half-integers cannot sum to zero. Hence \(c,d,z_i\) are integral. Reducing modulo 2 gives \(Q(z_2)=Q(z_0+z_1)\equiv Q(z_0)+Q(z_1)=0\), using the common norm. The baseline \(2F(c)+2F(d)\) is even. For the special centers \(c,3c\) the whole height is divisible by four: \((28c^3-4c)/3\) is a multiple of four and the norm \(u^2+3v^2\) is a multiple of four for equal-parity offsets. Thus at adjacent heights **both** four-row cores cannot carry full rotations with the same external singleton. This still permits a fully rotating predecessor and a different kind of successor, as at 5988.

**A change of singleton permits rotations at both endpoints.** Put \(w=72j+1\) for \(j\ge1\) and \(c=(w(w+1)/2-1)/36\). At center pair \((c,3c)\) use \((u,v)=(8,4)\) with singleton \(w\) below and \((8,2)\) with singleton \(w+1\) above. Both inputs have complete, distinct, positive three-phase orbits. Their upper pair loses \(3c(16-4)=36c\), and the singleton gains \(\binom{w+1}{2}=36c+1\). The lower pair \(c-8,c+8\) is shared. Thus the fixed-singleton obstruction has a concrete boundary even when both endpoints must rotate.

## The actual height address selects the editing phase

**PROVED.** Use the canonical Zeckendorf diagonal, one-based addresses, and the phase convention \(C=-7,A=5,B=-1\). The color at **address 5988 is B**. Indeed the 1414th B occurs at \(1414+2\lfloor1414\varphi\rfloor=1414+2\cdot2287=5988\). Its next two colors are C and A. The B phase at this height is precisely the signed offset \((-4,2)\) whose positive edit keeps 23 and 25. This aligns the numerical address with a phase before the move. [Color address formula and boundary convention](../ferrers_zeckendorf_stripe_lanes_20261203/README.md) · [Return map](PHASE.md)

There is an infinite version of this alignment with the external singleton **fixed at 25**. In the bounded-displacement construction take
\[
 u_j=30j+4,\quad c_j=360j^2+96j+7,\quad v_j=120j^2+32j+2,\quad z_j=(-u_j,v_j)
\]
and let \(n_j=F(25)+2F(c_j)+2F(3c_j)+c_j(u_j^2+3v_j^2)\). This starting height is a rational polynomial of degree six with positive leading coefficient. Prescribe the editing phase as B before consulting the word. The three states \(z_j,Rz_j,R^2z_j\) admit the explicit reading
\[
                   \ell_j(t)=-1-6\,\frac{\det(z_j,t)}{\det(z_j,Rz_j)}.
\]
The denominator is nonzero, and \(I+R+R^2=0\) gives the readouts \((-1,-7,5)\) in order. At \(j=0\) this is exactly the original reading \(-1+6(t_1+2t_2)/7\). It is a parameter-dependent observable away from the base.

Let \(\alpha=\varphi^{-2}\). The address \(n\) has color B precisely if \(0<\{\alpha n\}<1-2\alpha\). On every fixed arithmetic progression of parameters \(j\), the sequence \(\alpha n_j\) is equidistributed modulo one, by Weyl's polynomial criterion: its leading coefficient remains irrational after substitution of the progression. Hence a relative proportion exactly \(1-2\alpha=\sqrt5-2\) of the parameters are asymptotically selected at their own height. At every selected positive \(j\) the unit edit has four positive output rows. This is density in parameters. Through height \(X\) this fixed-mark polynomial family has only \(O(X^{1/6})\) starts.

In particular fix any precision \(23^k\). Taking \(j\equiv0\pmod{6\cdot23^k}\) makes every source and output index congruent to the base indices modulo \(6\cdot23^k\), hence the corresponding heights are congruent modulo \(23^k\). The *original* fixed phase reading also agrees modulo \(23^k\) on all three states, because 2 and 7 are units there. On this very progression the same proportion \(\sqrt5-2\) is selected by the exact, real Zeckendorf address. Thus arbitrarily precise agreement with the 5988 phase data coexists with a genuine positive integer unit edit and with an unbounded choice of centers. Over the rationals the original reading agrees on the entire orbit only for the original three states, as the [isolation theorem](PHASE.md) proves.
