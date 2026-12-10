# Exact reversal collisions in the Chan–Pak scalar closing readout

The recent [all-suffix entropy construction](https://github.com/eliottcassidy2000/math/commit/8ec8738c0ed77e9d0d17f613f6d4882a807c33a4) packs the full rooted pair into a scalar with a long terminal sink chain. What fails if one simply reads a short scalar instead? One source of genuine collisions is an exact *boundary-matched word reversal*. It can be classified, with a finite decision procedure, for every rational positive seed and terminal sink length.

Use [Hardy's literal two-graft interleaving](https://github.com/eliottcassidy2000/math/commit/5ef29eaeff57ecf5a97007ec6aa6a762257faf6f). A letter \(s\ge1\) costs \(s+2\) vertices and sends a rooted column \((D,U)\) through
\[
L_s=\begin{pmatrix}1&2\\2^{s+1}&2^{s+1}\end{pmatrix}.
\]
For an execution-order word \(w=s_1\cdots s_j\), write \(L_w=L_{s_j}\cdots L_{s_1}\). Append a fixed positive-letter tail \(T\), then \(k\ge0\) transitive sinks and the final strong singleton. The output is \(\ell_kL_TL_w x\), with \(x=(D,U)^\top>0\) the seed and \(\ell_k=(1,2^k)\).

**Theorem.** For any nonpalindromic \(w\), its reverse gives exactly the same scalar if and only if
\[
L_{\operatorname{rev}T}\binom{2^k-1}{1-2^{k-1}}\ \text{is proportional to }x.
\]
The equality then holds for *every* middle word \(w\). For each positive rational ray \(x\) and \(k\) there is at most one tail \(T\) in the full transitive suffix alphabet with this property. In particular the empty tail cannot match a positive seed. The criterion concerns reversal pairs, not all possible scalar collisions.

## Why reversal has a single boundary condition

Put \(J=\begin{pmatrix}1&2\\2&2\end{pmatrix}\), with determinant \(-2\). For every \(s\),
\[
J L_s=L_s^\top J,\qquad
J L_{\operatorname{rev}w}=L_w^\top J .
\]
Thus \(J L_w-L_w^\top J\) is skew-symmetric. It is nonzero for nonpalindromic \(w\): the positive ratio \(t=D/U\) is sent by \(L_s\) into the strictly disjoint interval \((2^{-s-1},2^{-s})\), hence applying the two equal-length words to the same positive seed and peeling the intervals forces identical words if their matrices are equal. In dimension two a nonzero skew form has zero pairing only between proportional vectors. The output difference between the two words is precisely the pairing of \(J^{-1}(\ell_kL_T)^\top\) with \(x\) under this skew form. The first vector is \(L_{\operatorname{rev}T}J^{-1}\ell_k^\top\), proving the criterion.

The common adjoint identity also holds for every more general suffix matrix \(\bigl[\begin{smallmatrix}h&2h\\c&c\end{smallmatrix}\bigr]\) (as for directed-cycle suffixes in the original Hardy alphabet). In any such alphabet the boundary match is automatically sufficient. Necessity for an individual word needs its matrix to differ from the reversed matrix, guaranteed by the disjoint interval decoder for the positive transitive alphabet.

## Finite matching algorithm for the tail

The dual column \(v_k=J^{-1}\ell_k^\top\) is never strictly positive for \(k\ge0\), but its first positive letter is especially simple:
\[
L_s v_k=(1,2^{s+k})^\top.
\]
All later positive letters land in open disjoint ratio intervals as above, so one decodes the ray \(D/U\) backwards until a terminal power of two is reached or the ratio leaves their union. At a terminal \(t=2^{-b}\), the first letter on the dual side must have length \(b-k\). It is allowed exactly when \(b>k\). If the letters already peeled are \(s_1,s_2,\ldots,s_j\) in that order, the actual closing tail is \(T=s_1s_2\cdots s_j(b-k)\): reversal flips the dual-side execution word. A non-dyadic ratio not in a decoding interval is a rejection, as is a dyadic terminal outside \(b>k\).

The procedure always terminates on a rational ray. In lowest terms \(t=p/q\), a permitted inverse with \(c=2^{s+1}\) gives \((p',q')=(2q-cp,cp-q)>0\) before reduction; their sum is the old \(q<p+q\). In fact this is a direct test for any \(k\) at once: the peeled prefix is independent of \(k\), and only the last tail letter changes. No tournament is built using an inverse step.

## Literal collisions and a fixed-residue family

The literal transitive triple at its source gives \(x=(1,4)^\top\). For closing length \(k=0\) take \(T=(2)\). The interiors \((1,2)\) and \((2,1)\) leave rooted pairs \((513,2248)\) and \((481,2280)\) after the tail, and both finish at the same strong Hamilton count **2761 at order 15**. At \(k=1\), use \(T=(1)\) instead; the corresponding pairs are \((513,1124)\), \((481,1140)\) and the order and scalar are again unchanged, since one trailing singleton went from the suffix to the sink chain. In general a positive prefix \(P\) on this seed uses the tail \(\operatorname{rev}P\,(2-k)\) for \(k=0,1\). The factorization gives a cheap way to identify, or deliberately avoid, this exact symmetry in readout design.

For any fixed \(e\ge1\), take \(k=0\) and two different free letters \(a,b\ge\max(1,e-1)\), with \(n\) copies of each in the interior. With the common terminal letter 2 the order is fixed. After the first long letter \(D=9\) and \(U\equiv0\pmod{2^e}\); all later free letters preserve those two residues. The terminal scalar equals \(9D+10U\), so all words finish at \(81\bmod2^e\). There are \(\binom{2n}{n}\) distinct rooted pairs after the tail, by stripping the positive word. Except for the palindromes (at most \(2^n\)), the interiors form distinct two-word reversal classes, each a scalar collision in that same order and residue. This counts pairs of distinct coded **states** with equal output, not the number of distinct collision values or of unmarked isomorphism classes. It neither limits the packed pressure lower bound nor rules out injective scalar subfamilies.

## Checks and archive transfer

Exact BigInt checks compared the finite matching algorithm with direct scalar readouts in 2,335,800 cases: positive integer rays \(1\le D\le12,\ 1\le U\le18\) plus the triple's 13 prefixes of length at most two over \(1,2,3\); \(k=0,\ldots,4\); tails of length at most three over \(1,2,3,4\); nonpalindromic interiors of length at most three over \(1,2,3\). All predictions matched, with 1,296 hits. Reproducible loop: enumerate those finite inputs, test the ratio algorithm, and compare the two scalar products computed by left-to-right positive iteration.

The [archived one-outlier binary reversal law](https://github.com/eliottcassidy2000/math/commit/a8a5c8278377717c5fc630ab26940c76dd05dea4) suggested testing reversed interiors while distinguishing fixed boundary choices; the [older one-/two-apex collision census](https://github.com/eliottcassidy2000/math/commit/057f7b27c88cb2aaf3a92c7fced5169cb7edfd1a) suggested comparing more than one scalar readout. The immediate cue was the new projective-pressure work: the same ratio that makes cost nearly additive also makes the boundary-match test decidable.
