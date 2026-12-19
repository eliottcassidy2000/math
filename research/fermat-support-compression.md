# A near-quadratic weight bound two squarings before the Fermat target

**PROVED conditional on primality.** Use
\[
 k=2^n,\quad P=F_n=2^k+1,\quad D=k-n-1,\quad
 x_t=3^{2^t}\bmod P,\quad n\ge3.
\]
Let \(w\) denote the least number of signed powers of two representing
a residue. Assume \(P\) is prime. Then
\[
              w(x_{D-2})\gg \left(\frac n{\log(2n)}\right)^2.    \tag{1}
\]
The next two weights are 2 and 1. More generally, for fixed
\(0<\epsilon<1\), **simultaneously** for every integer \(j\) with
\(v_2(j)=D-2\) and every \(|u|\le2^{(1-\epsilon)n}\),
\[
       w(3^{j+u}\bmod P)\gg_\epsilon
                       \left(\frac n{\log(2n)}\right)^2.          \tag{2}
\]
Here \(u\) shifts the exponent of 3. One increment multiplies the residue by 3.

This strengthens the asymptotic lower bound in the
[early Pépin test, §6](fermat-early-pepin.md#6-a-necessary-collapse-in-signed-binary-weight).
That note gives the useful numerical bound 27 at \(n=33\).
The constants below are much larger. **OPEN** whether the actual
base-three orbit avoids this drop at all \(n\ge33\). Even at a
prime the lower bound is compatible with the next two weights.

The proof adapts the common sample and integer substitutions from
[Hou and Yang, *A near-quadratic lower bound for sets with no unique sums*, §§3–4](https://arxiv.org/pdf/2610.09349).
Their theorem about subsets of a group of prime order does not apply
to our exponent positions, which wrap modulo a power of two.
We prove the version needed here. The critical replacement is that
in a field every pair of nonzero partial sums has nonzero product.
This allows blocks of **all** sizes. We track the carry offsets
and give the argument in detail.

## 1. The orbit and the equation to be lifted

Put \(L=k/2,\ i=2^L\pmod P\), and \(j_0=2^{D-2}\).
By the early Pépin test, \(3^{2j_0}=x_{D-1}\) is a power of two
times \(1+i\). Since \((1+i)^2=2i\), the same holds for
\(3^{2j}\) whenever \(j/j_0\) is odd, including negative odd
integers.

We allow any nonzero rational multiplier \(A/B\) with
\(A,B\in\mathbb Z\) prime to \(P\). Multiplying a residue
by any power of two preserves \(w\) in both directions.
Rotate \((A/B)3^j\) in this way to a residue \(z\) satisfying
\[
         B^2z^2=2^e A^2(1+i)\pmod P,\qquad e\in\{0,1\}.       \tag{3}
\]
Indeed rotation changes the exponent in the square by an arbitrary
even integer. Write
\[
   w=w(z),\qquad T=B^2w^2+2A^2,\qquad H_0=1+\lfloor\log_2 T\rfloor.
\]
Our explicit inequality is
\[
            L\le H_0(16w^{13})^{512\sqrt w+1}.                 \tag{4}
\]
Only the first factor charges the size of the multiplier.
For (2) use \(A/B=3^u\) in lowest terms. If \(w\le n^2\), then
\(\log_2 H_0\le (1-\epsilon)n+O(\log(2n))\).
Taking logarithms in (4) gives (2). Larger \(w\) already suffices.
Taking \(A=B=1,j=j_0\) gives (1).

## 2. Comparisons across every rectangle

Suppose \(L>H_0\), as otherwise (4) holds. Choose a shortest
representation \(z=\sum_{j'=1}^w s_{j'}2^{a_{j'}}\pmod P\)
with \(s_{j'}=\pm1\) and \(0\le a_{j'}<k\), absorbing sign
changes from \(2^k=-1\). No nonempty subsum is zero by minimality.

Expand (3) into \(T\) signed terms, keeping repeated terms.
Each exponent has form
\[
                 v\cdot a+fL+c+h .
\]
On the left \(v\) is the sum of two coordinate unit vectors,
allowing repetition, and \(f=c=0\).
On the right \(v=0, f\in\{0,1\}, c=e\). Initially \(h=0\).
Use the [carry procedure](fermat-sparse-torsion.md#recording-the-carries).
Compare any two terms with exponent difference \(2rL\).
Cancel if opposite after the sign adjustment \((-1)^r\), otherwise
double one by retaining the smaller \(h\) and incrementing it.
Each survivor of height \(h\) accounts for at least \(2^h\)
initial terms. This ends in the empty sum since distinct remaining
exponents modulo \(k\), with signs adjusted, cannot sum to zero
modulo \(P\).

Record every comparison
\[
    (v-v')\cdot a=(2r-f+f')L+(c'+h'-c-h).
\]
Thus the full integer system has form
\[
             Ra=KL+\delta,\qquad
             |\delta_j|\le H_0,\quad |K_j|\le 5 .              \tag{5}
\]
For the latter bound use \(0\le v\cdot a<4L\) and \(L>H_0\).

Here is the key property. For **every** two disjoint nonempty sets
\(U,V\) of digit indices, some comparison has exactly one of its
two representatives of type \(U\times V\), meaning one digit in
each set in either order. Otherwise these terms would have merged
and cancelled entirely among themselves. Their initial sum equals
\[
          2B^2\left(\sum_{j'\in U}s_{j'}2^{a_{j'}}\right)
              \left(\sum_{j'\in V}s_{j'}2^{a_{j'}}\right),
\]
nonzero modulo \(P\) since \(P\) is prime. The claim is about the
representatives actually retained during the comparisons.

## 3. Fewer variables with controlled coefficients

We will express the actual positions as
\[
                  a=S y+v_0 L+c_0                               \tag{6}
\]
in at most \(512\sqrt w\) integer variables \(y\), such that each
row of this expression has weighted norm at most \(2w^{13}\).
The norm of a linear expression in variables, \(L\) and 1 is
the sum of the absolute coefficients, with only the coefficient
of 1 divided by \(H_0\). All substitutions use integer coefficients.

At any stage there are permanent variables, and active variables
\(X_1,\ldots,X_m\) corresponding to disjoint nonempty blocks of the
original positions. Each position in block \(i\) equals \(X_i+g\).
Other positions equal \(g\) alone. The offsets \(g\) may use
permanent variables, \(L\) and 1 and have norm at most \(H\).
Initially take singleton blocks with \(H=1\). Making an active
variable permanent removes its block from the active list and
adds at most 1 to the offset bound.

For each two different active blocks \(i,j'\) apply §2 to select
one actual comparison whose active part is
\[
        X_i+X_{j'}-\sum_{a'\in\nu_{ij'}}X_{a'} ,
\]
where \(\nu_{ij'}\) is a multiset of size at most two and
\(\nu_{ij'}\ne\{i,j'\}\). Repetitions are counted. Use one record
per unordered pair. A relation from a record or a difference of
two records is useful if its active part, up to sign, is
\(X_i-X_j\) with distinct indices or just \(X_i\).
These give edges between active vertices or to a formal root.

**Sampling claim.** If \(m\ge64\), one can make at most
\(64\sqrt m\) variables permanent so that at least \(m/2\)
of the original active vertices are either made permanent or
incident to useful relations in the new active list.

First form all the useful relations just described. If at most
\(m/2\) vertices are isolated, nothing needs to be made permanent.
Otherwise let \(I\) be the isolated vertices. For fixed \(i\in I\)
and partners \(j'\in I\setminus\{i\}\), the target multisets
\(\nu_{ij'}\) avoid both vertices. Indeed cancelling a shared index
would supply a useful relation. The multisets are pairwise distinct
for fixed \(i\), since two equal targets would give a useful
difference at the two partners.

Assign to each partner \(j'\) a label \(t_{j'}\). For targets
of size two choose one of the two entries, using any vertex at
most \(\lceil\sqrt m\rceil\) times. This follows from Hall's
theorem with that many copies per vertex. A subfamily on \(a\)
vertices has size at most \(\min(m,a(a+1)/2)\le a\sqrt m\).
For smaller targets take \(t_{j'}=j'\), increasing the maximum
load by at most one. These choices may depend on \(i\).

Take two independent samples of the active vertices, each with
independent inclusion probability \(p=8/\sqrt m\). Make their
union permanent. A partner succeeds for \(i\) when \(j'\) lies
in the first sample and \(t_{j'}\) in the second. This leaves
at most one target entry active. Thus either \(i\) was made
permanent or its relation is now useful.

For the number \(Z\) of successful partners of a fixed \(i\)
we have \(\mu=\mathbb E Z=(|I|-1)p^2\ge31\) and
\[
              \mathbb E Z^2\le \mu^2+\mu(1+\lceil\sqrt m\rceil p)
                        \le \mu^2+10\mu .
\]
Indeed different partners with distinct labels have independent
events. Each partner shares its label with at most
\(\lceil\sqrt m\rceil\) others, with joint probability \(p^3\).
Cauchy–Schwarz gives \(\Pr(Z>0)\ge31/41\).
Previously incident vertices stay incident unless made permanent.
Thus the expected number covered is at least \(31m/41\).
The union of samples has expected size at most \(16\sqrt m\),
so the event of exceeding \(64\sqrt m\) costs at most \(m/4\)
in this expectation. Since \(31/41-1/4>1/2\), the claim follows.

**One round.** Apply the claim. Of the remaining active vertices
with active neighbours, partition them into stars of at least two
vertices using the available edges. Indeed a minimal edge cover
of their graph has a degree-one endpoint on every edge, hence
consists of stars. Express each leaf in terms of its center.
Vertices with only a root edge can be expressed using permanent
variables and the two fixed coordinates alone. Leave the isolated
vertices untouched. This gives at most \(3m/4\) active variables,
since every star eliminates at least half its vertices, and makes
the surviving blocks unions of the appropriate old blocks.

After the promotions each offset has norm at most \(H+1\).
A record uses at most four offsets and its own fixed part of
norm at most 6. A useful relation therefore has nonactive part
of norm at most \(2(4(H+1)+6)\). Each position needs at most
one such substitution. The new bound is
\(H+1+2(4(H+1)+6)\le32H\).

Repeat until fewer than 64 active variables remain and retain
those as permanent. The number of promotions is at most
\[
    64\sqrt w\sum_{r\ge0}(\sqrt{3/4})^r+8\sqrt w
      \le512\sqrt w .
\]
For the final term use \(\min(64,w)\le8\sqrt w\).
The number of rounds is at most \(\log_{4/3} w\), since the last
round, if present, started with at least 64 active variables.
Hence \(H\le32^{\log_{4/3} w}\le w^{13}\), and final promotion
costs at most one more. This proves (6).

## 4. The last determinant and the obstruction

Substitute (6) into **all** of (5). We have
\[
   R'y=K'L+\delta',\qquad R'=RS,\quad K'=K-Rv_0,\quad
   \delta'=\delta-Rc_0 .
\]
The row norm for this system with its constant column divided by
\(H_0\) is at most \(8w^{13}+6\le16w^{13}\).

Assume (4) fails. Let \(r\le512\sqrt w\) be the rational rank
of \(R'\). Adjoining \(K'\) does not increase the rank.
Indeed in any potentially nonzero augmented minor of size \(r+1\),
the \(r\) columns from \(R'\) span its column space, so we may
replace \(K'\) by \(-\delta'/L\). Hadamard's bound makes the
absolute determinant at most
\(H_0(16w^{13})^{r+1}/L<1\), forcing zero.
An absolute nonzero basis minor \(d\) of \(R'\) satisfies
\(d\le(16w^{13})^r<L\). At rank zero put \(d=1\).
By Cramer's rule \(R'u'=dK'\) for an integer vector \(u'\).
Then
\[
                        R(Su'+d v_0)=dK .                       \tag{7}
\]

For completeness, let \(U=Su'+d v_0\), \(d=2^a q\) with \(q\)
odd, \(L=d\ell+c\), \(0\le c<d\). Since \(L\) is a power of
two greater than \(d\), \(2^a\mid c\). Choose a complex primitive
fourth root \(\eta\), a primitive \(2^{a+2}\)-th root
\(\theta\) with \(\theta^d=\eta\), and
\(\alpha=\theta\,2^{-c/d}\).
Then \(\alpha^d=\eta2^{-c}\). In every signed digit substitute
\[
                  2^{a_j}\mapsto2^{a_j-\ell U_j}\alpha^{U_j},
                  \qquad i\mapsto\eta .
\]
For a comparison in §2 with coefficient \(K_j=2r-f+f'\),
the ratio of its unsigned lifted terms is
\((2^c\alpha^d)^{K_j}\eta^{f-f'}=(-1)^r\) by (5) and (7).
Thus all carries and cancellations still work. They give the exact
characteristic-zero equality
\[
                (B\widetilde z/A)^2=2^e(1+\eta).
\]
As in the [sparse torsion proof](fermat-sparse-torsion.md#lifting-to-characteristic-zero),
this is impossible. The lifted terms lie in the field obtained
from the dyadic cyclotomic field generated by \(\theta\) by
adjoining \(2^{1/q}\). Enlarge the cyclotomic part to include the
sixteenth roots of unity. A square root of \(2^e(1+\eta)\)
would then supply \(2^{(2e+1)/4}\), hence \(2^{1/4}\).
The enlarged cyclotomic field contains \(\sqrt2\) but omits
\(2^{1/4}\), since a subfield of an abelian Galois extension
is Galois over the rationals. The remaining extension has odd
degree by Eisenstein for \(X^q-2\) and coprimality with the
cyclotomic degree. It cannot supply the missing quadratic
extension. This proves (4).

## 5. Finite controls

Run the [checker](../04-computation/experiments/fermat_support_compression.py).

    python3 -B 04-computation/experiments/fermat_support_compression.py
    python3 -OB 04-computation/experiments/fermat_support_compression.py

**FINITE-EXACT.** For \(F_3,F_4\), breadth-first distances from
zero using all signed powers give the exact last three weights
\((3,2,1)\) and \((7,2,1)\).
For every \(0\le j<P-1\) with \(v_2(j)=D-2\) and each
\(u=-1,0,1\), the checker constructs one shortest rotated word
and one complete sequence of carries. It verifies the escaping
comparison for every ordered pair of disjoint nonempty subsets
of that word, totaling 992 and 117,632 pairs respectively.
For \(F_5\) the actual \(x_{D-1}\) misses all rotations of
\(1+i\). These checks exercise the orbit and rectangle step.
The asymptotic compression bound uses the proof above.
