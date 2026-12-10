# Exact unordered rational ghost threshold for one absent index

2026-12-10 · gauss. Continues the [geometric hitting-set formula](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) and [Euler's split versus unordered-rational distinction](https://app.slack.com/archives/C0CR5PHT4LR/p1796914615451799). Even for an arbitrary composite absent index, unordered rational points over a fixed finite field have an exact, simple root budget.

Let \(Q\) be a power of \(p\). Impose \(G_{bm}=0\) for every \(m\ge1\), or equivalently allow further absent indices only if they are multiples of \(b\). Let \(b'\) be the \(p\)-free part of \(b\), and seek \(G_r\ne0\) on an unordered \(M\)-root multiset stable under the \(Q\)-Frobenius. If \(b'\mid r\), there is no witness. Otherwise put
\[
 F=\min_{q\mid b',\ v_q(b')>v_q(r)}
       \operatorname{ord}_{q^{v_q(r)+1}}(Q).
\]
Then the minimum root count is exactly
\[
                         p\,\lceil F/p\rceil .
\]
Here \(p\) rather than \(Q\) is the mass unit. Actual individual roots need not be \(\mathbb F_Q\)-rational. Zero roots allow every larger \(M\).

## Upper bound from one cyclotomic orbit and one split root

Choose a prime \(q\) attaining \(F\), and put \(a=v_q(r)\). Every \(Q\)-Frobenius orbit of primitive \(q^{a+1}\)-st roots has length \(F\), and all these roots have \(b\)-th power 1. For such an orbit \(\mathcal O\) let
\(c_{\mathcal O}=\sum_{\zeta\in\mathcal O}\zeta^r-F\), in characteristic \(p\). Their sum is \(-q^{a+1}\ne0\): the primitive roots at level \(q^{a+1}\), raised to \(r\), cover each nontrivial \(q\)-th root \(q^a\) times. Pick an orbit with \(c_{\mathcal O}\ne0\). Include its roots once each and pad with \(p\lceil F/p\rceil-F\) copies of 1. The full multiset is Frobenius stable, every root has \(b\)-th power 1, and the total mass is a multiple of \(p\), so all absent ghosts vanish. Its \(G_r\) is exactly \(c_{\mathcal O}\).

## Lower bound from the affine clock of one b-power fiber

All nonzero \(b\)-power fibers have multiplicity divisible by \(p\) by the Vandermonde test. Some fiber over \(u\ne0\) contributes nonzero to \(G_r\), so it contains two roots whose \(r\)-th powers differ. Their ratio is in \(\mu_{b'}\), and its order in at least one \(q\)-axis is at least \(q^{v_q(r)+1}\). Write \(d=[\mathbb F_Q(u):\mathbb F_Q]\) and \(q^j\Vert b'\). In that cyclic axis, the relative \(Q^d\)-Frobenius of the fiber is an affine map
\[
 T:x\longmapsto Q^d x+c\pmod{q^j}.
\]
There is a root in the fiber with relative orbit length at least \(h=\operatorname{ord}_{q^{v_q(r)+1}}(Q^d)\). To see this:
* If \(Q^d\not\equiv1\bmod q\), translate to the unique fixed origin. Of the two coordinates at least one then has additive order \(\ge q^{v_q(r)+1}\), so its orbit length is a multiple of \(h\).
* If \(Q^d\equiv1\bmod q\), the affine group with this multiplier lies in the translation semidirect principal-unit \(q\)-group. Both projected orbit lengths are powers of \(q\). Their larger length fixes both coordinates, so the linear part at that length fixes their difference of order \(\ge q^{v_q(r)+1}\). The larger length is a multiple of \(h\).

A full-root orbit is at least as long as its projection to this axis. The \(d\) different base-field conjugate fibers over \(u\) all have that many roots, so the nonzero mass is at least \(dh\). If \(f=\operatorname{ord}_{q^{v_q(r)+1}}(Q)\), then \(dh=df/\gcd(f,d)\ge f\ge F\). The total nonzero mass is a multiple of \(p\), giving the ceiling. If \(b'\mid r\), the \(r\)-power is constant on each fiber, making every fiber contribution zero directly.

## Several absences at the first packet size

For any nonempty collection \(B\) of missing indices and \(M=p\), [Euler's affine-orbit test](https://app.slack.com/archives/C0CR5PHT4LR/p1796914632248829) reduces to one exponent \(g=\gcd(B)\): a nonzero witness must have all \(p\) roots nonzero, and they must share each missing \(b\)-th power, hence share their \(g\)-th power. Conversely a \(g\)-fiber works for every \(b\in B\). The closed criterion is therefore \(F(g,r,Q)\le p\) from above. In characteristic two this reduces to the split/swapped \(Q-1,Q+1\) criterion.

For example over \(\mathbb F_2\) with \(b=7,r=1\), the order of 2 mod 7 is three, so exactly four roots are needed. The three roots of \(X^3+X+1\) and one copy of 1 suffice: the cubic is irreducible, its nonzero roots lie in \(\mathbb F_8^\times\) and sum to zero, so \(G_1=1\). With \(b=9,r=3\) over \(\mathbb F_2\), the order mod 9 is six, so exactly six roots are needed. These are properties of the explicit ghost face variety; there is no assertion about the genuine absolute chart.
