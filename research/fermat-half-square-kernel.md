# Three reads of the half-square count

**PROVED.** Use the [first-round word](fermat-first-round-rank.md)
\(a=1_{U^2\cup3U^2}\) at \(P=2^k+1,\ k=2^n,\ n\ge3\).
One can write down a null vector at **every** index by a local rule on a
second count. The vector is all ones at a prime. At a composite it has weight
at most \(P/(4k+1)\) and is independent of the all-ones vector. The rule
uses neither the factorization nor the unit test. Proving the vector differs
from all ones throughout \(n\ge33\) is **OPEN**.

## Three reads for one vector

On \(\mathbb Z/P\) set
\[
 h(x)=\#\{1\le j\le (P-1)/2:j^2=x\}\pmod 2,\qquad
 b(x)=h(x)+h(3^{-1}x).
\]
Count *all* starts in the indicated half, including nonunits. This reads the
low bit of that count. The first-round word itself reads the parity of the
binary digits of a different count.

Choose any \(y\) with \(b(y)=1\), for example the least positive one. Such
a \(y\) always exists. The vector
\[
 \boxed{N_y(x)=[x=0]+b(x)\big(b(x-y)\lor b(x+y)\big)}
\]
is killed by \((a(i+j))_{i,j\bmod P}\). The inner operation is inclusive
OR, so two successful signs still give a one.

**Proof.** Use prime powers \(p^e\parallel P\) in the proof only. Each
\(p\equiv1\pmod{4k}\) since 2 has order \(2k\) and is a square. The Jacobi
sign of 3 is negative. Call a prime negative if 3 is a nonsquare there.

Write \(G_p\) for the additive axis zero in every CRT coordinate except
possibly \(p^e\). On this axis put
\[
 C_p=\{x\ne0:v_p(x)\text{ even}\},\qquad
 D_p=\{x:v_p(x)=0\},\qquad
 E_p=\{x\in C_p:x/p^{v_p(x)}\text{ square modulo }p\}.
\]
Here the valuations and divisions use just the local coordinate.

For a nonzero local target of valuation \(v<e\), the square-root count
is zero unless \(v\) is even and the normalized residue is a square.
In that case it is \(2p^{v/2}\), from the two simple roots modulo
\(p^{e-v}\) and the free upper digits. At zero it is
\(p^{\lfloor e/2\rfloor}\). Multiply the local counts and pair opposite
roots. At a nonzero global target, dividing by two leaves odd parity
precisely for one nonzero coordinate, with the specified square condition.
At zero, remove the root zero before dividing by two. The count before
removal is \(1\bmod4\), so \(h(0)=0\). Thus
\[
 \operatorname{supp}h=\bigsqcup_p E_p,\qquad
 \operatorname{supp}b=\bigsqcup_{p\ \mathrm{negative}} C_p.
\]
This proves existence of the mark.

For \(y\in C_p\) marked, a marked \(x\) on a different axis has both
\(x\pm y\) off the support. On the same axis unequal valuations retain the
smaller even valuation for both signs. For equal valuations at least one
sign avoids cancellation of the first nonzero digit since \(p\) is odd.
Consequently \(N_y=\delta_0+1_{C_p}\).

Fix a row \(i\). In the sum of \(a(i+x)\) over \(x\in D_p\), the local
residue ranges over every value modulo \(p\) except that of \(i\), each
an odd number of times. With the other coordinates fixed, the full sum is
zero modulo two since each allowed square class has even size. Hence the
sum is \(a(i)\). Each lower layer in \(C_p\setminus D_p\) has even size
and leaves all residues modulo the distinct primes unchanged. Adding the
term at zero now gives zero. This proof also works for any local square-class
read extended by zero off the units.

At a prime \(C_p\) consists of every nonzero residue. A composite Fermat
number has at least two distinct prime divisors, as in the
[first-round calculation](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).
Then \(N_y\) contains zero and misses every unit. Its weight is
\[
 1+(p-1)\!\!\sum_{\substack{1\le s\le e\\s\equiv e\ (2)}}p^{s-1}
 \ \le\ p^e\ \le\ P/(4k+1).
\]
The vectors for distinct marked axes are independent together with the
all-ones vector in this case, by testing a unit and then each axis.

## All kernel generators from the same half count

**PROVED.** The additive translates of \(2r\) explicitly constructed
vectors span the full first-round kernel, with \(r=\omega(P)\). To recover
the axes of *either* sign, join distinct points \(x,y\in\operatorname{supp}h\)
when \(h(x-y)=1\). This relation is symmetric since \(-1\) is a square.
Its components are exactly the \(E_p\), each with graph diameter at most
two.

Indeed no edge crosses axes. Every lower layer of \(E_p\) is adjacent to
every top point in \(H_p=E_p\cap D_p\). On the top reduce modulo \(p\).
For the multiplicative square subgroup \(L\subset\mathbb F_p^\times\), the
possible ratios for a step or a stay are
\[
 S=\{1\}\cup\{t\in L:1-t\in L\}.
\]
There are \(p-1\) solutions of \(u^2+v^2=1\), by factoring over
\(\mathbb F_p\) using a square root of \(-1\). Four have a zero coordinate.
The others give \((p-5)/4\) distinct values of \(u^2\), so
\(|S|=|L|/2\). In fact \(SS=L\). To see this, observe that
\(S^{-1}=S\) since \(-1\) is a square. The map \(t\mapsto 1-t\)
permutes \(S\setminus\{1\}\), so in \(\mathbb F_p\)
\[
 \sum_{t\in S}t=1+\frac{p-5}{8}=\frac38\ne0.
\]
A missing ratio \(z\in L\setminus SS\) would force \(zS=L\setminus S\)
by disjointness and equal sizes. The sum over \(L\) is zero. Comparing
sums forces \(z=-1\), impossible since \(1,-1\in S\) by squareness of 2.
Paths between distinct top residues lift
arbitrarily. Two points with the same top residue can go through twice
that residue since 2 is a square. This proves the diameter bound.

Generate the additive subgroup of each component to obtain \(G_p\).
Its additive generators are exactly \(D_p\), so \(H_p\) is recovered
by intersecting with the component. The bit \(b\) at any component point
gives its negative flag \(\epsilon_p\). Thus these instructions only use
the half count and operations on the cyclic group. Choose one negative
component \(p_0\) by any mark in \(b\) lying in the half-count support.
Take the following list, with indicators added in characteristic two.

* The all-ones word.
* \(\delta_0+1_{D_p}\) for each component.
* \(\delta_0+1_{H_p}\) for each positive component.
* \(1_{H_p}+1_{H_{p_0}}\) for each negative component except \(p_0\).

**Proof of completeness.** Work over a splitting field in characteristic
two, indexing additive frequencies by \(t\) and writing \(d\) for their
order. The all-ones word covers frequency zero. Since \(D_p=G_p\setminus
pG_p\), its Fourier value is \([v_p(d)=1]\) by subtracting subgroup sums.
Hence the second family covers precisely the orders other than
\(Q=\operatorname{rad}(P)\).

On order \(Q\) the Fourier value of \(1_{H_p}\) is the local square sum
\(\gamma_p(t)\in\mathbb F_2\) of the
[first-round transform](fermat-first-round-rank.md#the-fourier-image-is-a-single-translate).
The multiplicity of each lift is odd. The nonsquare sum is
\(1+\gamma_p(t)\). Thus the transform of \(a\) on this layer is
\[
 \prod_p\gamma_p(t)+\prod_p\big(\gamma_p(t)+\epsilon_p\big).
\]
It is one precisely when all positive bits are one and the negative bits
are all equal. There is at least one negative bit, so the two products
never contribute together. The last two families vanish simultaneously
on exactly these patterns within the layer. Outside the layer the
transform of \(a\) is zero by the first-round theorem.

The union of the listed Fourier supports therefore equals the zero set
of the transform of \(a\). Reversing the output rows gives cyclic
convolution since \(a\) is even. Translates span precisely the coordinates
in that union by Fourier inversion, and field extension preserves rank.
This proves the assertion, including at repeated prime factors.

## Boundary and reproduction

The sign-independent component rule and the three-read vector expose the
same obstacle. In fact \(N_y(1)=b(1)=[P\text{ prime}]\) for Fermat
numbers here. This is an exact reduction to a single half-count parity,
with no bound on its value at unknown indices.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_half_square_kernel.py`.
The checker compares the construction with all predicted axes, tests
each possible mark, and compares the translation ideal with the kernel
computed independently by polynomial division. Of the test moduli only
257 is a Fermat number. The others include positive and negative
components, mixed signs, and prime powers with lower layers.

## The exact first Pascal mask on an individual axis

**PROVED.** Every nonempty selection of valuation layers on one axis
gives a null vector after a possible correction at zero. There is a
closed formula for its first odd mask. Put
\[
 B_p=2^{v_2(p-1)},\qquad
 I\subseteq\{0,\ldots,e-1\},\qquad
 A_I(T)=\sum_{i\in I}T^i,\qquad
 j=\operatorname{ord}_{T=1}A_I(T)
\]
over \(\mathbb F_2\), with \(I\ne\varnothing\). Use the word
\[
 f_I=[0\in I]\delta_0+\sum_{i\in I}1_{p^iD_p},
\]
where \(p^iD_p\) is the **set** of multiples of the top layer by
\(p^i\). This word is in the kernel by the direct row sum above. With
\(q=P-1\), its first mask in numeric order satisfies
\[
 \boxed{\min\bigg\{s:\bigoplus_{\substack{1\le r\le q\\
                  (r-1)\,\&\,s=0}} f_I(r)=1\bigg\}
       =(j+1)B_p-1.}
\]
In particular the top layer gives \(B_p-1\). For \(N_y\), write
\(L=\lceil e/2\rceil\) and \(m=2^{v_2(L)}\). Then its mask is
\((2m-1)B_p-1\) because
\(A_I(T)=(1+T^{2L})/(1+T^2)\). The whole list of attainable first
masks is \(B_p-1,2B_p-1,\ldots,eB_p-1\). Indeed \((1+T)^j\)
selects exactly the binary submasks of \(j\) for each \(0\le j<e\).

**Proof.** The mask parity is the coefficient of \(X^s\) in
\[
 F_I(X)=\sum_{r=1}^{q}f_I(r)(1+X)^{r-1}.
\]
To see this, reverse \(r\mapsto P-r\), which preserves the word and
complements all \(k\) bits of \(r-1\), then use the binary binomial rule.

Use the [substitution lemma](fermat-first-round-masks.md#why-collisions-of-equal-depths-are-ordinary-carries)
with \(\sigma_d\) acting by substitution of \((1+X)^d+1\) and
\(\Delta_p=1+\sigma_p\). Put \(u=P/p^e\). A valuation layer \(i\)
consists of the multiples of \(up^i\) excluding the multiples of
\(up^{i+1}\). Subtracting the two finite geometric sums gives
\[
 F_I(X)=\frac{(1+X)^P+1}{1+X}\,
    \sigma_u\Delta_p A_I(\sigma_p)(1/X).
\]
The lemma gives \(\operatorname{ord}_X\Delta_p^a(1/X)=aB_p-2\) for
every \(a\ge1\). The expansion of \(\Delta_p A_I(\sigma_p)\) in
powers of \(\Delta_p\) starts at exponent \(j+1\), and later exponents
have strictly higher order. The odd substitution \(\sigma_u\) preserves
order and the prefactor adds one, proving the formula.

## Adjacent half counts distinguish two components from three

**PROVED.** The integer overlap of adjacent half counts is
\[
 \sum_{x\bmod P} h(x)h(x+1)=
 \begin{cases}
 (P-5)/4 & P\text{ prime},\\
 2 & \omega(P)=2,\\
 0 & \omega(P)\ge3.
 \end{cases}
\]
At a prime the count is \(|S|-1\) from the graph proof, by setting
\(t=-x\). At a composite a unit difference requires the two occupied
axes to cover all coordinates. For two coordinates the only possibilities
for \(x\) are \((-1,0)\) and \((0,-1)\), both valid because \(-1\)
is a square. Neither pair extends to three consecutive occupied points.

In the other direction put \(t=2^{k/2}\). At a prime \(P\) we have
\(t^2=-1\) and \((t\pm1)^2=\pm2t\). Both 2 and \(-1\) are fourth
powers since the order \(2k\) of 2 divides \((P-1)/4\) and
\(-1=2^k\). Thus both \(t\pm1\) are squares, as is \(t\) itself.
Consequently
\[
 h(t-1)h(t)h(t+1)=[P\text{ prime}].
\]
The local triple is a decision criterion. Excluding it at every large
index remains **OPEN**.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_half_square_masks.py`.
The adjacent counts at \(F_3,F_4\) are \(63,16383\), and both triples
occur. On the four auxiliary composites from the kernel checker the
overlaps are \(2,2,0,2\). The checker compares the first binomial moments
of every nonempty layer selection, using the polynomial \(F_I\) directly
for moduli whose length minus one is not a power of two. At
\(17^3\cdot73\) the 17-axis gives 15 for the top layer and 47 for the
even valuations.

## All words determined by the gcd

**PROVED.** There is a single Pascal calculation for arbitrary mixtures
of axes and valuation layers. It also describes *every possible* first
mask on this space, accounting for cancellation between different primes.

Write \(L_d(r)=[d\mid r]\) for \(d\mid P\), including
\(L_P=\delta_0\). Every word depending only on \(\gcd(r,P)\) has a
unique expansion \(f=\sum_{d\mid P} c_d L_d\) by triangularity on the
divisor lattice. Its exact kernel condition is
\[
                 \bigoplus_{Q\mid d\mid P} c_d=0.
\]
Indeed the Fourier transform of \(L_d\) indicates frequencies whose
order divides \(d\), and the nonempty support of the first-round
transform has order \(Q\) throughout. Therefore **every** such word
on the nonzero residues extends uniquely at zero to a kernel word.

For masks alone use a different adjustment. Keep \(c'_d=c_d\) for
\(d<P\) and put \(c'_P=\bigoplus_{d<P}c_d\) over proper divisors.
This sets the central value to zero and leaves all masks unchanged.
Assume the restriction to the nonzero residues is nonzero.

Choose a power of two \(B\ge4\) dividing every \(p-1\), for instance
\(B=4k\). Use the ordinary integers \(w_d=(d-1)/B\) and put
\[
  J=\min\Big\{j:\bigoplus_{d\mid P}c'_d
                   \binom{w_d}{j}=1\pmod2\Big\}.
\]
The polynomial \(\sum_d c'_d(1+Y)^{w_d}\) is nonzero by distinct
degrees and has zero constant term, so \(J\) exists and is positive.
Then
\[
 \boxed{\text{first mask of } f
      =\operatorname{ord}_{Z=1}\left(\sum_{d\mid P}c'_d Z^d\right)-1
      = BJ-1.}
\]
In particular the calculation uses a single sparse polynomial on the
divisors. It needs no squarefreeness assumption.

**Proof by binary unions.** Put \(Y=X^B\) and
\(v_w=(1+Y)^w+1\). The sparse polynomial at \(Z=1+X\) is
\((1+X)\sum_d c'_d v_{w_d}\), of order \(BJ\) in \(X\).
For the physical word, summing the geometric progression for each
\(L_d\), now including its value at zero before cancellation, gives
\[
 \sum_{r=1}^{q}f(r)(1+X)^{r-1}
  =\frac{(1+X)^P+1}{1+X}
    \sum_{d\mid P}\frac{c'_d}{X+(1+X)v_{w_d}} .
\]
Expand each reciprocal as
\(\sum_{j\ge0} X^{-j-1}(1+X)^j v_{w_d}^j\). This converges formally
because \(v_{w_d}\) has order at least \(B\) in \(X\), taking the
order of zero to be infinite. The \(j=0\) contribution cancels and
\(j=1\) has order \(BJ-2\) before the prefactor.

To control every higher power at once, write \(I(j)\) for the binary
positions of the ones in \(j\). Then
\[
 v_w^j=\prod_{i\in I(j)}
          \sum_{a_i\ge1}\binom{w}{a_i}Y^{2^i a_i}.
\]
The product of the chosen binomial parities is
\(\binom{w}{A}\bmod2\) for \(A=\bigvee_{i\in I(j)}a_i\), the
**bitwise union** of the labels. Summing with weights \(c'_d\)
therefore kills every choice with \(A<J\). Each remaining exponent
of \(Y\) satisfies
\[
  \sum_i 2^i a_i\ \ge\ A+j-|I(j)|\ \ge\ J+j-|I(j)|.
\]
For \(j\ge2\), \(B(j-|I(j)|)>j-1\) since
\(j-|I(j)|\ge\lfloor j/2\rfloor\). Even after the negative powers of
\(X\), these terms are strictly later than \(BJ-2\). The prefactor
has order one, proving the formula.

**All attainable values.** Let \(T=\{w_d:d\mid P\}\) and
\(R(T)\) the possible first degrees of nonempty binary combinations of
\((1+X)^u\) with \(u\in T\), temporarily including degree zero. Take
\(R(\varnothing)=\varnothing\) and \(R(\{0\})=\{0\}\). For a binary
split at \(M\), the highest power of two at most \(\max T\), let
\(T_0\) and \(T_1\) be the lower and upper halves, subtracting \(M\)
from the upper indices. Then
\[
 R(T)=R(T_0\cup T_1)\ \cup\ \big(M+R(T_0\cap T_1)\big).
\]
Indeed below degree \(M\) the two halves fold together by
\((1+X)^M=1+X^M\). A vanishing fold requires equal coefficients on
each duplicate and zero on unpaired indices by independence of the
distinct lower powers. The surviving upper half can use exactly the
intersection. Discard degree zero to impose even coefficient sum.
It follows that the first masks of nonzero gcd-dependent kernel words
are exactly \(Bj-1\) for positive \(j\in R(T)\).

For example if \(P=pp'\) with distinct primes and
\(B=2^{v_2(p-1)}=2^{v_2(p'-1)}\), the possible first masks are
\(B-1,2B-1,q-1\). The depths agree because \(pp'-1=2^k\), and \(q/B\) is divisible by four
since \(p,p'\ge B+1\). In fact \(w_1=0\), \(w_P=q/B\), and the other
two indices are odd, and their sum is \(q/B-Bw_pw_{p'}\). Thus they are distinct
and opposite modulo four. Together with zero
their first three Pascal rows are independent since the odd indices
differ modulo four. The overlap in the top split contributes just
\(q/B\). At \(F_5\) this gives \(127,255,2^{32}-1\), and at \(F_6\)
it gives \(255,511,2^{64}-1\).

**FINITE-EXACT.** The same checker enumerates all nonzero physical
divisor coefficient choices on the preceding moduli and on \(F_5,F_6\).
It compares the subset test, the split recurrence for attainable masks,
the sparse polynomial multiplicity and direct low-bit counts on
multiples of each divisor. For the constant
physical word the direct value is \(q-1\) at every Fermat length. On
auxiliary moduli the identity computes binomial moments. Only the conversion by bit
complement to physical masks requires the Fermat length.
