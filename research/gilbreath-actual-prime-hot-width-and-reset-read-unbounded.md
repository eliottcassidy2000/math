# The actual-prime Gilbreath audit has no uniform hot-width bound

[Euler's sparse Lucas replay](https://github.com/eliottcassidy2000/math/blob/f4f2493fb21eddb539c446073f8fcc14b427bd0f/research/gilbreath-actual-prime-sparse-lucas-audit-through-fifty-million.md) reached 99,999,989 with an integer head of at most 174 and no reset certificate exposing more than 175 cells. Those are finite measurements. In fact **neither a uniformly bounded hot head nor a uniformly bounded prefix-sum certificate is possible on the actual consecutive primes.** The proof is unconditional, using Maynard's cluster theorem with an elementary CRT collar. This is a limit of the proof strategy, not a violation of Gilbreath's conjecture.

For an odd prime \(p\), let \(a_j(p)\) be the \(j\)-th absolute difference (starting at \(j=0\)) of the consecutive odd-prime half-gap tape, using the window ending at \(p\). In the sparse replay it is the entry at index \(j\) of the halved right edge. A value \(a_j>1\) is genuinely hot: its parity is not its integer value.

**Theorem.** For every two integers \(R,B\ge1\) there are arbitrarily far out clusters of actual consecutive primes, with a last prime \(p\), for which

* some \(j\ge R\) has \(a_j(p)\ge B+1\);
* if \(q\) is the genuine next prime, \(\sum_{j=0}^{R-1} a_j(p)<(q-p)/2-1\).

Indeed the conclusion is simultaneous for a single prime \(p\). Moreover, for every **fixed** index \(j\), \(a_j(p)\) is unbounded along the actual primes as \(p\) varies. The latter follows by reading the appropriate earlier prime in the same cluster.

## Produce one prime cluster with two long empty collars

Fix any desired lower cluster size \(R+1\). Choose \(K=K_{R+1}\) large enough for the fixed-linear-forms case of [Maynard's dense clusters theorem, Theorem 3.4](https://doi.org/10.1112/S0010437X16007296). Choose an admissible set \(\mathcal H\) of \(K\) distinct nonnegative shifts with maximum \(H\). For example take \(0,W,\ldots,(K-1)W\) where \(W\) is divisible by every prime \(\le K\); larger primes see fewer than a full residue system. The cluster size and \(H\) are fixed before the collar length.

Choose \(L>H^2+2B+2\), enlarging \(L\) if needed. For every offset in \([-L,-1]\cup[H+1,H+L]\), assign a different prime larger than \(H+2L+1\). Impose that \(X+\) that offset is divisible by its assigned prime, and solve all the congruences as \(X=Mn+b\). No assigned prime divides a protected \(b+h\), since the difference of its protected and guarded offsets is nonzero and smaller than the prime. Thus the tuple \(Mn+b+h\), \(h\in\mathcal H\), is admissible: at a prime dividing \(M\) every form is already a unit, and at other primes the affine change from \(n\) to \(X\) is invertible. These coefficients are fixed. Maynard gives arbitrarily large \(n\) with at least \(R+1\) prime values among the protected forms. At large \(n\) every guard does make its number composite, since that number exceeds the assigned prime. We do **not** require every protected position to be prime or every unprotected interior position to be composite.

List **all** actual primes in \([X,X+H]\) as \(p_0<\cdots<p_\ell\), so \(\ell\ge R\). The gap immediately before \(p_0\) is greater than \(L\), and the gap immediately after \(p_\ell\) is greater than \(L\). The interior half-gaps are at most \(H/2\), and \(\ell\le H\).

## Keep the large left-gap address and use the true right-gap bound

Call the half-gap leading into \(p_0\) \(G>L/2\). The halved right-edge entry \(a_j(p_j)\) is the apex of the actual half-gap block consisting of \(G\) followed by the \(j\) interior half-gaps through \(p_j\). Taking absolute differences of a sequence in \([0,H/2]\) leaves it in that interval. Thus, at each step, the contribution at the left address of this marked block can drop by at most \(H/2\), independently of every other sign or older prime gap. In particular
\[
 a_j(p_j)\ \ge\ G-jH/2 \ >\ B+1\quad (0\le j\le\ell),
\]
using \(\ell\le H\). For a specified fixed \(j\), start with \(R\ge j\); varying the fixed choices and then taking arbitrarily large clusters proves unboundedness at that index. At \(p=p_\ell\), index \(\ell\ge R\) witnesses the unbounded hot head on the authentic prime tape, not an admissible synthetic tape.

At \(p_\ell\), each edge entry \(a_j\) for \(0\le j<\ell\) reads only small interior half-gaps and is at most \(H/2\). In particular the tested prefix of length \(R\) is at most \(RH/2\le H^2/2\), whereas the next-gap requirement is \((q-p_\ell)/2-1>L/2-1>H^2/2\). So such a prefix **cannot certify the next-gap inequality**. If the full inequality holds, this stopping-by-nonnegative-prefix mechanism needs more than \(R\) entries; if it fails, the proposed sufficient reset proof fails there for a different reason. Neither conclusion asserts that the actual wall height leaves one. Nor does it rule out a different certificate, such as one that can prove a whole-block sum without reading a prefix.

This also says a fixed 256-bit parity window with no fallback cannot justify the sparse replay forever: either a required reset property fails earlier or some exact hot array access eventually lies beyond every fixed window. The Lucas fallback remains valid.

**Archive transfers.** The [guarded CRT prime offsets](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) force composites without mistaking admissibility for primes; partial occupancy from Maynard suffices here, so no Dickson assumption remains. The [exact reset envelope](https://github.com/eliottcassidy2000/math/blob/2a67a0a1bdc4b1fc9a40c758ff409f654b91375f/research/gilbreath-terminal-reset-sharp-excess-monoid-and-single-skip.md) distinguishes a whole-prefix sum from a marked exit. The [signed all-precision alias](https://github.com/eliottcassidy2000/math/blob/7a92f9aedecf2dc6ed461525c0fd81af1423f613/research/gilbreath-all-precision-quadratic-ramp-sign-tape-alias.md) is a different obstruction on prescribed wheel templates; here hot positions occur on the actual consecutive-prime tape unconditionally.
