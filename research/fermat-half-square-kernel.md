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
