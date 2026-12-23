# Prescribed quotients on both sides and the size of the missing corrections

**PROVED.** There is an absolute integer \(A>0\) such that for all
large real \(N\), every \(1\le M\le N^{1/(20A)}\), and every residue
\(r\bmod M\) represented by odd numbers, there are strong tournaments
on \(O(\log N)\) vertices in pairs differing by one arc, with
\[
 L_-<L_-+2<N<L_+<L_++2,\qquad L_\pm\equiv r\bmod M,
 \qquad |L_\pm-N|\ll N^{3/10}(\ln N)^{199} M^A .
\]
The implicit constant is absolute. Each pair uses a suffix with no
adjacent ones on one flank, and its complement on the other.
The construction works for powers of two, primes and mixed moduli
with the **same** exponent. The constants are very large.
At \(N=23+2n\) and \(r=N\bmod M\) the signed *integer* quotients obey
\[
 L_\pm=N+M j_\pm,\quad j_-<0<j_+,\quad
 |j_\pm|\ll N^{3/10}(\ln N)^{199} M^{A-1}.
\]
These inequalities do not give intermediate quotients. In fact the last
section proves an obstruction to **any** exact argument confined
to these near-balanced addresses, even using all sums and ignoring
the run and residue constraints.

The [previous three-tenths window](chan-pak-uniform-three-tenths-window.md)
had an extra \(\exp(O((\ln\ln N)^2))\) in place of the fixed
power of the logarithm. Two changes matter. A short-arc logarithmic
integral finds a large **normalized** moment, which need not be the
first nonvanishing moment. A coefficient bound at the endpoint
of a Chebyshev polynomial retains this gain. The independent
[logarithmic suffix theorem](chan-pak-logarithmic-period-free-switches.md)
makes the modulus range uniform.

## The sum and the crossing

Use the ordinary lower count \(L(a,b)\) in the suffix theorem.
The [six-site Farey switch](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md)
gives the second count \(L+2\) by an arc reversal. Inherit from
the previous window the following estimates for \(m=a+b\equiv-1\bmod D\)
with \(D\) dyadic. Take
\[
 p=735/2560,\quad t=603/2560,\quad E=140-1280pt,\quad
 Q=1280(a+p)(b+t)+E .
\]
Then
\[
 |L-Q|\le29(m/(2D)+D+|a-b|/2).                          \tag{1}
\]
Throughout a single block \(\lfloor a/D\rfloor\) constant, with \(m\)
fixed, \(D\le W\) and \(|a-b|\ll W\), neighboring actual counts
differ by \(O(W)\). This follows from the reversal formula for the
two complementary suffixes. It need not hold across a boundary.

Write \(X=\sqrt N,\ H=\ln X\), using natural logs in the estimates.
Take
\[
 D=2^{\lfloor\log_2(X^{1/5}H^{-98})\rfloor},\quad
 J=\lceil H^{496}\rceil,\quad W=\sqrt{XDJ}\asymp X^{3/5}H^{199}.
\]
Set \(q=29\) when \(29\mid M\), otherwise \(q=1\).
Put \(R=\sqrt{(N-E)/1280}\). Take \(m_0\) least with
\(m_0\equiv-1\bmod D,\ 111+353m_0\equiv r\bmod q\) and
\(m_0+p+t\ge2R\). This exists by coprimality. Put
\[
 m_j=m_0+qDj,\quad \theta=(m_0+p+t-2R)/(qD)\in[0,1),\quad
 A_0=qR/D,\quad B_0=4R/(qD).
\]
The smaller root \(a\) of \(Q(a,m_j-a)=N\), in block units, is
\[
 F(j)=\frac{a}{D}=\frac{m_j+t-p}{2D}
 -\sqrt{A_0}\,(j+\theta)^{1/2}
                    \left(1+\frac{j+\theta}{B_0}\right)^{1/2}.
\]
Set
\[
 k=\lfloor H/(1200\ln H)\rfloor,\quad
 l=\lceil10 k^2\ln k\rceil,\qquad \rho=1/(16(l+1)).
\]
We will find an integer \(J\le j\le2J\) with distance from \(F(j)\)
to the nearest integer at least \(\rho\).

## A signed difference that retains a normalized moment

Choose \(u_0,\ldots,u_l\in\{-1,0,1\}\), not all zero, such that
\(b_r=\sum_i u_i(i/l)^r=0\) for \(0\le r<k\), counting all terms
at \(r=0\). Subtract two subsets agreeing on all the corresponding
integer moments. There are at most \(\prod_{r<k}3l^{r+1}\)
moment lists, fewer than \(2^{l+1}\) for large \(k\).

Let \(h=\lfloor H/50\rfloor\), \(\tau=h/(12l)\).
**Claim.** Some \(k\le r\le h\) has \(|b_r|\ge\exp(-0.03H)\).

For \(P_0(z)=\sum_i u_i z^i\), the circular mean of
\(\ln|P_0(e^{ix})|\) is nonnegative. Indeed its leading coefficient
has absolute value one and a factor \(z-\alpha\) contributes
\(\ln\max(1,|\alpha|)\). Expand the logarithm for radii inside
the unit circle, and factor out \(\alpha\) for exterior roots.
At equality pass to the limit by integrability of the logarithmic
singularity, using \(|1-be^{ix}|^2=(1-b)^2+4b\sin^2(x/2)\)
for \(1/2<b<1\).

Outside \([-\tau,\tau]\) the logarithm is at most \(\ln(l+1)\).
Consequently some \(|x|\le\tau\) has
\[
   |P_0(e^{ix})|\ge\exp(-\pi\ln(l+1)/\tau)\ge e^{-0.027H}.
\]
Indeed \(\pi\ln(l+1)/(\tau H)\to12000\pi/1200^2<0.027\).
Taylor expansion to degree \(h\) along the real argument gives
\[
 P_0(e^{ix})=\sum_{r=k}^h b_r\,(\mathrm i lx)^r/r!
            + O((l+1)(\mathrm e/12)^{h+1}).
\]
The error is \(o(e^{-0.029H})\) by the integral remainder.
The sum of the absolute weights is at most \(e^{h/12}\).
This proves the claim. Merely retaining a nonzero integer moment
would have lost a factor \(l^r\).

## Turning the moment into a fractional part

Put \(T=J/(8l),\ z=J+\theta,\ s=\lceil H\rceil\). On \(0\le y\le1\)
take \(G(y)=\sum_i u_i F(J+iTy)\). The affine part vanishes.
Replacing the last radical involving \(B_0\) by one costs
\(O(l\sqrt{A_0J}\,J/B_0)=X^{-2/5+o(1)}\). Truncate the other radical
to obtain
\[
 U(y)=-\sqrt{A_0z}\sum_{a=k}^s
      \binom{1/2}{a}(Tl/z)^a b_a y^a .
\]
Since \(1/16\le Tl/z\le1/8\), the truncation error is
\(O((l+1)\sqrt{A_0z}\,8^{-s})=o(1)\), so \(\|G-U\|_\infty=o(1)\).
For \(0\le y\le H^{-485}\),
\[
 |U(y)|\le 2(l+1)\sqrt{A_0z}(H^{-485}/8)^k
           \le X^{2/5-485/1200+o(1)}=o(1).
\]
Yet for the index in the claim,
\[
 |[y^r]U|\ge\sqrt{A_0z}\,64^{-r}e^{-0.03H}>X^{0.28}
\]
eventually, since \(|\binom{1/2}{r}|\ge4^{-r}\) by the coefficient
recurrence.

To bound the cost of recovering a coefficient from the sup norm,
expand \(U\) in \(T_j(2y-1)\), where \(T_j(\cos x)=\cos(jx)\).
Each expansion coefficient is at most \(2\|U\|_\infty\) by cosine
orthogonality. For the shifted polynomial the coefficients \(c_a\)
satisfy
\[
 (a+1)(a+1/2)c_{a+1}=(a^2-j^2)c_a,\qquad c_0=(-1)^j .
\]
This follows by differentiating the cosine identity to give
\(y(1-y)T''+(1/2-y)T'+j^2T=0\) in the shifted variable.
Hence \(|c_r|\le4^r s^{2r}/(2r)!\) for \(j\le s\), and
\[
 |[y^r]U|\le 2(s+1)(\mathrm e s/r)^{2r}\|U\|_\infty
             \le X^{0.21}\|U\|_\infty
\]
eventually. Indeed \(2r\ln(\mathrm e s/r)\) increases up to \(s\)
and \(2\ln(50\mathrm e)/50<0.20\). Thus \(|U|\) exceeds one.

Take the first \(y_*\) with \(|U(y_*)|=1/4\). It exceeds \(H^{-485}\).
On \([0,y_*]\) expand in rescaled Chebyshev polynomials again.
Since \(|T_j'|\le j^2\) on \([-1,1]\) by the sine quotient formula,
the derivative bound is \(4s^3/y_*\) times the interval sup norm.
Rounding \(Ty_*\) down to an integer \(d\) therefore changes \(U\)
by at most \(s^3/(Ty_*)=o(1)\). Now \(|G(d/T)|=1/4+o(1)\).
If each \(F(J+id)\) were closer than \(\rho\) to an integer,
this signed sum would lie within \(1/16\) of an integer.
Since \(0\le id\le J/8\), this proves the required assertion.

## Crossing with both the residue and the ordinary count

At the chosen root \(a,b\asymp X\) and \(b-a\asymp W\).
The points \(\rho D/2\) to either side lie in the same block.
After rounding they give opposite proxy errors of size
\(\asymp W\rho D\). Estimate (1) costs \(O(X/D+D+W)\), which is
smaller by an unbounded factor because
\[
 \frac{W\rho D}{X/D}\asymp \rho H^{199-196}\longrightarrow\infty,
                   \qquad \rho D\longrightarrow\infty .
\]
For the suffix construction put \(P=2^K\). Choose an absolute
\(A\) large enough that \(P\ll M^A\) there. Then \(P\ll N^{1/20}\)
in the stated range, so \(P=o(\rho D)\) and \(P\mid D\).
Use one representative per complete \(P\)-cell between the rounded
endpoints. The first and last still bracket \(N\pm4\), since the
shift of at most \(2P\) sites costs \(O(PW)\). Adjacent chosen
representatives cost \(O(PW)\) by the same step bound. Take one
just before crossing \(N-4\) and one just after crossing \(N+4\).
Both members of each one-arc pair are then strictly on the required
side. The two actual addresses have \(O(\log N)\) bits, proving
the theorem.

## A matching exponent for the integer quotient in the aligned construction

**PROVED.** Fix \(C\ge1\), and at scale \(Y\) fix **any** modulus
\(M=M(Y)\ge1\) before selecting the target. Allow all pairs \(a,b>0\)
of odd sum with
\[
 \min(a,b)\le C\sqrt Y,\qquad |a-b|\le C Y^{3/10}(\ln Y)^{199}.
\]
Use every sum and every suffix, with no bit restrictions. For all
but \(O_C(Y/(\ln Y)^2)\) integers \(N\in[Y,2Y]\), including all
but that many prime targets, every **integer** quotient
\(j=(h-N)/M\) with \(h=L(a,b)\) or \(L(a,b)+2\) satisfies
\[
                         |j|>Y^{1/5}/(\ln Y)^{201}.            \tag{2}
\]
Now impose the alignment of our proof, namely
\(D\mid a+b+1\) for some dyadic \(D\ge cY^{1/10}(\ln Y)^{-98}\)
with fixed \(c>0\). Then, outside an exceptional set of the same
order with constant also depending on \(c\), the bound improves to
\[
                         |j|>Y^{3/10}/(\ln Y)^{299}.          \tag{3}
\]
In particular for fixed \(M\) the exponent \(3/10\) for the
**smallest attainable absolute integer quotient** is sharp up to
logarithms for almost all prime targets in this aligned family.
Take \(C\) sufficiently large and \(c\) sufficiently small to
include the construction across the whole dyadic range. One may
sum the exceptions over dyadic ranges to obtain \(o(Y/\ln Y)\)
exceptions up to \(Y\), with bounds scaled to the target and
constant factors adjusted. The elementary prime floor in the
[short-run note](chan-pak-short-run-addresses-and-quotients.md)
suffices for this interpretation.

Indeed there are \(O_C(Y^{4/5}(\ln Y)^{199})\) ordered address pairs.
For the aligned case every admissible sum plus one is a multiple
of the **least** allowed dyadic, so fixing the smaller address
leaves only \(O_{C,c}(Y^{1/5}(\ln Y)^{297})\) choices for the other.
There are then \(O_{C,c}(Y^{7/10}(\ln Y)^{297})\) ordered pairs.
For each of the two heights and every integer \(j\) the equation
\(N=h-Mj\) specifies at most **one** target. Multiplying each
count by twice the corresponding quotient bound plus one proves
(2) and (3). The argument counts quotients directly, so there is
no division by \(M\) on the right. The exception set may depend
on \(M\). A menu of \(S\) moduli costs a factor \(S\) by union
bound, including a menu of logarithmically many dyadic depths.

For exact attainment the size restriction on the smaller address
is automatic for \(C\ge1\), since \(1280ab\le L\).
More generally, to cover \(\gg Y/\ln Y\) prescribed primes in
this range, a construction supplying at most \(B(Y)\) distinct
heights per address pair in the above size bounds needs
\[
 B(Y)\gg Y^{1/5}/(\ln Y)^{200}\quad\text{without alignment},
 \qquad
 B(Y)\gg Y^{3/10}/(\ln Y)^{298}\quad\text{with alignment}.
\]
For instance, allowing every choice of a bounded number of arc
flips on \(O(\log Y)\) vertices adds only a polylogarithmic factor.
Even \(o(\log Y/\log\log Y)\) such flips give \(Y^{o(1)}\) choices.
Freely oriented new vertices can exceed that budget. A sequence
of many successor steps can also leave the specified neighborhood.

The [mixed-cycle threshold](chan-pak-mixed-cycle-correction.md)
constrains low positive defect even outside this family. The
[internal triangle](chan-pak-internal-triangle-quotient.md) gives
an exact formula for one such edit. Its cancellation of a bilinear
term still leaves an address-dependent count. These obstructions
are specific to the given constructions. The full
[Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
remains **OPEN** here.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_polylogarithmic_quotient_window.py)
uses integer roots and rational coefficient tests. It tries shorter
widths and offsets on \(2^b+23\) for \(b=256,1024,4096\), separately
with \(q=1,29\), and checks the signed quotients for \(M=q,16q,48q\).
It also tests a planted exact count using the previous window's
frozen-residual criterion. The large analytic threshold is not
inferred from those examples.

    python3 -B 04-computation/experiments/chan_pak_polylogarithmic_quotient_window.py
    python3 -OB 04-computation/experiments/chan_pak_polylogarithmic_quotient_window.py
