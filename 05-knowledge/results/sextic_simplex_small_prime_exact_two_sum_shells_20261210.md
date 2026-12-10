# Exact sextic simplex two-sum images at the four exceptional primes

December 10, 2026. The [sextic basis theorem](https://github.com/eliottcassidy2000/math/commit/8dcbbb38503fc67d1dbb84aa3e6a409b5e37cf77) says the two-sum problem for \(d=7p^a-1\) is exceptional only at \(11,13,19,31\), for \(p\ge11\). Two of those primes have hidden partial classes in addition to the entirely missing residues: one is a full smaller ball, and the other is an even-valuation shell.

Let \(P=p^a\), multiply the original output by \(46080=2^6\cdot6!\), and define the occupied chart
\[
G(u)=46080\binom{P(u+7)/2-1}{7P-1},\qquad F(u)=(u^2-1)(u^2-9)(u^2-25).
\]
Then \(G\equiv F\pmod{p^2}\) coefficientwise by the occupied-branch reduction, including \(G=F\) if \(a=0\). The degree \(7P-1\) is even, so \(G(-u)=G(u)\) exactly by the falling-factorial reflection. Write \(C=G(0)\), so \(C\equiv-225\pmod{p^2}\).

| Prime | Empty classes in the multiplied coordinate | Additional partially attained class |
|---|---|---|
| 11 | \(4,5,9,10\) | none |
| 13 | \(1,2,10\) | class \(5\): exactly \(2C+p^2\mathbb Z_{13}\) |
| 19 | \(1,15,17\) | class \(6\): exactly \(2C+\{0\}\cup\{2C+w:v_{19}(w)\in 2\mathbb Z_{\ge1}\}\), with the union interpreted as the translated shell and its center |
| 31 | \(17\) | none |

Every other class is full, including every class at every other \(p\ge11\). At \(13\) the partial class has relative Haar measure \(1/13\) inside its parent; at \(19\) its relative measure is \(1/20\).

## Exact replay and analytic repair

At the four primes, enumerate \(F(u)+F(v)\bmod p\), and mark an entry regular if at least one of \(2u(3u^4-70u^2+259)\), \(2v(3v^4-70v^2+259)\) is nonzero. The absent classes are in the table. The only attained but unmarked classes are \(5\bmod13\) and \(6\bmod19\), each attained only by \((u,v)=(0,0)\) in the residue field. Neither is a one-slot value, and neither is zero, so inactive branches cannot contribute to these classes. The same reasoning excludes inactive branches for the empty classes: the occupied one-slot image is already in the occupied pair image because an occupied root gives a zero value modulo \(p\). Every regular pair lifts to its entire class, and for primes outside the table use the sextic theorem.

On the zero disc, the even analytic chart has
\[
G(pz)=C+p^2 z^2 A(z),\qquad A(z)\equiv259\pmod p,
\]
with unit \(259\) at \(13,19\). The same square-root reparameterization as in the [quartic shell theorem](quartic_simplex_two_sum_exact_padic_shell_image_20261210.md) makes this exactly \(C+p^2\lambda z^2\), for a unit \(\lambda\). Thus both remaining fibres come down to \(2C+p^2\lambda(u^2+v^2)\). At \(13\), \(-1\) is a square, and the product of two independent linear forms \(u\pm\sqrt{-1}\,v\) takes all integral values. At \(19\), \(-1\) is a nonsquare, and the unramified norm gives precisely the even valuations. This yields the table at every depth, not just mod \(p^2\).

At residue precision \(p^r\) the partial \(13\)-class has \(p^{\max(0,r-2)}\) represented values. The partial \(19\)-class has \(1+\sum_{2\le 2j<r}(p-1)p^{r-2j-1}\) represented values, counting its critical center. Thus the split and nonsplit charts can have identical first residue records but exact different growing-scale counts.
