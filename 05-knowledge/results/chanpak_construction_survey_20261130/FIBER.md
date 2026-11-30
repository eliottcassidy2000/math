# How many ordinary tournaments can read a symmetry quotient?

**PROVED, with FINITE-EXACT strong-class coefficients.** The quotient of the carousel seven-tournament can be read exactly on the first two transitive payload sizes. No single ordinary host reads it at three sizes. Among hosts that get the first two sizes right, one nine-vertex tournament has the smallest error **on every payload simultaneously**. For the Paley seven-tournament the entire set of ordinary universal readers has generating function $2z^8/(1-z)^2$.

## What is being transported

Fix a rooted tournament $(F,v)$. Replace $v$ by any nonempty tournament $O$, retaining uniform exterior arrows, and count the resulting directed Hamiltonian paths. Let $c_r(O)$ count ordered covers by $r$ nonempty directed paths and write $h=c_1(O)$. The inherited expansion is $H(F[v\leftarrow O])=\sum_r a_r c_r(O)$. The coefficient $a_r$ counts external orders with $r$ separated slots. Runs in a large module have maximum $1+\mu$, where $\mu$ is the maximum matching of the exterior edges directed from the root's out-neighbors to its in-neighbors. Call a root *guarded* when $\mu\le1$. The root, its two contact sets, and its ordered slots are retained. The vertex identities of the original quotient tournament are forgotten. [Matching and slot theorem](../presentation_to_path_matching_guard_20261130/README.md)

The [crossed Paley construction](../crossed_paley_fibre_lift_20261130/README.md) normalized the Hamiltonian count of the cyclic substitution $C_3[B,O,1]$ by the automorphism order of $B$. The resulting functions are $105h+87c_2$ for Paley7 and $V(O)=309h+259c_2$ for carousel7. The Paley case has an ordinary eight-site reader and a three-edit correction. The carousel case previously had only a bounded failed search. We combine the slot register with the [strong-class grammar](../chanpak_minimal_core_grammar_20261122/README.md) and the much earlier [ordered-component strong inventory](../../../04-computation/experiments/h_spectrum_multiplicities_20261021/audit_S50/README.md). A virtual symmetry quotient can agree with small physical tests even when later slots force it to fail.

## The all-order class grammar

Write $U_d(z)$ for the ordinary generating function by order for unmarked tournament isomorphism classes of height $d$. Allow the empty tournament at $d=1$. Define $S_{a,b}(z)$ to count rooted **strong** guarded classes with coefficients $(a,b)$. For $b>0$ the corresponding series for arbitrary rooted guarded classes is exactly
\[
R_{a,b}(z)=\sum_{d\mid\gcd(a,b)}
   S_{a/d,b/d}(z)\sum_{ij=d}U_i(z)U_j(z).
\]
Every rooted tournament splits uniquely into the ordered components strictly before its root component, the root component, and the ordered components strictly after it. A directed Hamiltonian path concatenates these factors, even after substituting for the root. The two exterior factors multiply *every* slot coefficient by $d$, the product of their heights. Conversely each such triple of rooted and unrooted classes gives one rooted class. A positive second coefficient puts the root in a nontrivial strong component. The same divisibility argument applies to any specified prefix of slot coefficients even when later slots survive.

In particular, if the first two coefficients are coprime, only a transitive prefix and a transitive suffix may be added. Their series is $(1-z)^{-2}$. The strong part at fixed first coefficient is finite by the Busch strong minimum. In a fixed strong class one counts root **orbits** for $S$; the finite enumeration below scans vertex positions, identifying their classes when needed. [THM-4810, strong-fibre spectrum](../../../01-canon/theorems/THM-4810-h-spectrum-atlas-strong-fibres-exact-low-spectra-complement-parity-invariant-score-monotonicity-paley-budgets.md)

## The carousel can interpolate exactly two widths

Set $T_m$ equal to a transitive $m$-vertex payload. For $m\ge1$ put $d_r(m)=c_r(T_m)=r!\,{m\brace r}$, since choosing one of the $r$ named slots for each vertex determines the increasing path in that slot. In particular $V(T_m)=259\cdot2^m-209$. Let $E f(m)=f(m+1)$. The recurrence $Ed_r=r(d_r+d_{r-1})$ gives, for $r\ge3$,
\[
(E-1)(E-2)d_r=(r-1)(r-2)d_r+2r(r-2)d_{r-1}+r(r-1)d_{r-2}.
\]
The operator kills $d_1,d_2$. If the root is unguarded, $a_3>0$ by applying the matching theorem to $T_3$, and the final term for $r=3$ is strictly positive at every $m\ge1$. The consecutive secant slopes of $H(F[v\leftarrow T_m])$, plotted at abscissas $2^m$, therefore strictly increase: the slopes are $(E-1)H/2^m$. Such a sequence meets an affine line at most twice. A guarded host already gives an affine function of $2^m$; two equalities would force its entire profile to be $(309,259)$.

**FINITE-EXACT.** At height 309 the 30, 62, 21 and 10 strong classes at orders 8 to 11 have 404 guarded root positions combined. None has slope 259. Coprimality of 309 and 259 rules out all further ordinary guarded readers via the class grammar. Thus **every rooted host agrees with the carousel at most two transitive widths**. A library of $k$ fixed hosts covers at most $2k$ widths.

**Equality and the least third coefficient.** Search now for *all* roots giving 309 and 827 at widths one and two, allowing a third visit. Exactly twelve positions survive. Their third coefficients are 52 (six positions), 64 (four), and 66 (two). The nine-vertex host with outgoing masks
\[
 (2,8,259,21,263,159,63,95,235),\qquad v=5
\]
has counts $309,827,2175$ on $T_1,T_2,T_3$. Its root has only two in-neighbors, so no fourth run is possible. Consequently
\[
H(F[5\leftarrow O])=V(O)+52c_3(O)
\]
for every nonempty payload. Every other host hitting those first two widths has error **at least** $52c_3(O)$ on each $O$, since every higher coefficient is nonnegative. In particular 312 is the forced minimum overshoot at width three. This is an instance where one retained extra coordinate gives a sharp interpolation bound and its equality case.

**A different optimum when the error must stay bounded.** For a fixed ordinary host define the loss to be the supremum over all nonempty $O$ of $|H(F[v\leftarrow O])-V(O)|/H(O)$. Its minimum over ordinary hosts is **4**. An unguarded host has unbounded loss on $T_m$ since the positive third slot grows as $3^m$. A guarded host with slope different from 259 also has unbounded loss on these chains. With slope 259 the loss is exactly $|a_1-309|$. Heights are odd. The coprime cases $a_1=307,309,311,313$ have no matching guarded root; 305 has exactly two, one root in each of two strong order-nine classes. A witness is the upper-triangle code 100729862 at root 8, with bits read as in the replay. Thus every optimal reader realizes $V(O)-4h$, and their complete order generating function is $2z^9/(1-z)^2$. The minimax reader and the exact two-width interpolator optimize different stated quantities.

## Any $k+1$ widths decide universal equality with a $k$-slot target

**PROVED.** Fix $k\ge1$ and arbitrary real coefficients $b_1,\ldots,b_k$. If a fixed rooted ordinary host agrees with $\sum_{j=1}^k b_j c_j$ at any $k+1$ distinct positive transitive widths, it agrees on **every tournament payload**. This gives a finite interpolation criterion independent of the host order. A host allowing $k+1$ visits can match at most $k$ widths.

To see this, the matrix $D_{m,r}=r!{m\brace r}$ on positive indices has nonnegative minors. Before multiplying its columns by $r!$, the entry counts weighted lattice paths from $(-m,0)$ to $(-r,r)$ with north steps of weight one and east steps at height $y$ of weight $y$. Indeed the $m-r$ east steps occupy weakly increasing positive heights in $1,\ldots,r$. Their weight sum is the complete homogeneous polynomial of degree $m-r$ in $1,\ldots,r$, which obeys the Stirling recurrence and boundary values. Take zero when $m<r$. The sources and sinks appear in compatible boundary order in the region $y\ge0$, $x+y\le0$. In the determinant expansion, switching tails at the first intersection cancels every intersecting family. Every disjoint family must preserve the source–sink order and contributes nonnegative weight. For columns $1,\ldots,j$ and any $j$ increasing positive row indices $m_i$, the minor is strictly positive. Match $(-m_i,0)$ to $(-i,i)$ by going north to height $i$ and then east. The resulting paths are disjoint and have positive weight.

At the claimed $k+1$ widths take the matrix with columns $D_1,\ldots,D_k$ and the physical readout. Its determinant vanishes if the readout equals the virtual target there. By multilinearity the determinant is also the sum over $r>k$ of $a_r$ times the minor for columns $1,\ldots,k,r$. All summands are nonnegative. If the host admits more than $k$ visits, the matching theorem on $T_{k+1}$ gives $a_{k+1}>0$ and the corresponding minor is strictly positive. This contradiction forces all higher slots to vanish. The positive consecutive-column minor on any $k$ of the test widths then recovers the first $k$ coefficients. Equality of the slot coefficients implies equality for arbitrary payloads by the external-order decomposition.

The same criterion extends to several disjoint homogeneous ports. Suppose the target is separately a linear combination of the first $k_i$ slots in its $i$th payload when the others are fixed. If a fixed physical template agrees on a product grid of $k_i+1$ distinct positive transitive widths in each coordinate, it agrees on all payload tuples. Apply the one-port theorem to the first coordinate at every fixed grid point in the other coordinates, then to the second at every now-arbitrary first coordinate, and continue. In particular two two-slot inputs require at most nine prescribed tests.

## Splitting the payload at an ordered seam

Even permitting two separately homogeneous input ports cannot give a universal lift on all ordered joins $X\oplus Y$. The two-slot count allowing empty slots, $P=2h+c_2$, and $h$ both multiply under ordered joins: the two component paths in each slot concatenate in order. In particular $V=259P-209h$. Taking $Y=T_1$ forces the ordinary port for $X$ to realize $(827,518)$ after fixing the second site. The coefficients are coprime. The same obstruction applies if one first appends or prepends a singleton to every arbitrary payload and then tries to realize the normalized result with one uniform port.

**FINITE-EXACT.** [Capped strong enumeration](FIBER_COLLAR.cpp) begins at the directed triangle and takes every mixed one-site extension of height at most 827. Such extensions stay strong. Conversely every strong tournament of order at least four has a strong deletion by Moon, and insertion preserves or increases the number of Hamiltonian paths. Canonical digraph labels identify isomorphic children. The last nonempty level is order 13. No guarded position at height 827 has slope 518. The 382 strong classes at height 827 contribute 1,068 guarded positions over all orders. This excludes the stated two-port construction, leaving open constructions that choose a different exterior from the target or split the payload by a different operation. [Counts by order](FIBER_COLLAR.out)

## Paley multiplicity and the exact cost of its correction

For $(105,87)$ the possible exterior multipliers are 1 and 3. The residual strong profile $(35,29)$ is absent. At $(105,87)$ exactly two strong rooted classes occur, of order eight, each the converse of the other. At $(101,87)$ there are also exactly two strong rooted classes, again a converse pair at order eight. Each pair independently yields the ordinary generating function $2z^8/(1-z)^2$ over all host orders. The two alternatives $(103,87),(107,87)$ are absent at every order. In particular no universal two-path correction per unit $h$ can be made to the Paley reader while keeping its second slot coefficient.

**PROVED with a finite edit bound.** Three exterior arc reversals are necessary and sufficient to go from any member of the first family to *some* member of the second, minimizing over both endpoints and host orders. For the lower bound, identify roots in a hypothetical one- or two-edit pair. Their strong eight-site cores share the root. Delete everything outside their union, preserving both endpoint profiles since all such vertices lie in transitive exterior components at both ends. This leaves one of the two initial strong cores with at most seven exterior singleton sites divided between its two ends. The replay tests every one- and two-arc change on those sources, including changes incident to the root, comparing candidate end cores up to root-preserving isomorphism. None of the 228,732 choices works. The archived three physical reversals occur away from the root and hence remain three at every payload size. This lower bound concerns the *two prescribed readouts*; a pair of graphs selected separately for a single numerical target has additional freedom.

Run `python3 FIBER.py` from this directory for the low census and edit proof. The code uses the [inherited inventory](../../../04-computation/experiments/h_spectrum_multiplicities_20261021/audit_S50/inventory_375.json) and the [existing path and slot routines](../crossed_paley_fibre_lift_20261130/replay.py). For the independent 827 ceiling, on a Homebrew nauty installation run

```sh
c++ -O3 -std=c++17 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all -I/opt/homebrew/include -L/opt/homebrew/lib FIBER_COLLAR.cpp -lnauty -o /tmp/chanpak-fiber-collar
/tmp/chanpak-fiber-collar
```
