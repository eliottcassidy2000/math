# Two glued cyclotomic phase depths transfer Jordan length

Euler's [central phase digits](https://app.slack.com/archives/C0CR5PHT4LR/p1797060326800899) keep a folded frame over a ring of ramified scalars. Here the comparison is instead the action of one \(p\)-power central return on a full \(\mathbf Z_p\)-lattice. Integral gluing of two rational phase depths is visible even after reduction mod \(p\), by an exact transfer of Jordan length.

Let \(T\) preserve a lattice \(\Lambda\), and suppose its rational space has precisely the cyclotomic types \(p^b,p^a\) with \(0\le b<a\), each with arbitrary multiplicity. Write \(e_j=\varphi(p^j)\) for \(j>0\), \(e_0=1\). A depth-0 block is trivial. Unglued summands contribute Jordan blocks of lengths \(e_a\) and \(e_b\) for \(T-1\) mod \(p\). Every glued pair has a seam length \(1\le\ell\le e_b\) and contributes instead the two lengths
\[
                  e_a+\ell,\qquad e_b-\ell ,
\]
omitting a zero block. These possibilities exhaust all lattices with the stated rational types. The seam multiset is intrinsic and each choice is realizable. For example, at \(p=3\) the depths 9 and 3 give \((6,2)\) when unglued, \((7,1)\) with one shared digit, and \((8)\) with two. In the dyadic case \(p=2\), any nonzero seam preserves the full order \(2^a\) modulo 2; without a seam it drops to \(2^{a-1}\) (including the identity at \(a=1\)). The order is always retained modulo 4. At odd \(p\) the full order survives already modulo \(p\), with or without gluing.

This is a statement about the restriction to the cyclic return, not simultaneous classification of the whole noncommuting frame. It extends the familiar trivial/cyclotomic/regular types at \(a=1\); see [Reiner on integral cyclic representations](https://msp.org/pjm/1978/78-2/pjm-v78-n2-p16-s.pdf#page=13) for the classical representation-theoretic context.

## The common residue module

For \(j>0\) put \(O_j=\mathbf Z_p[\zeta_{p^j}]\) and \(t_j=\zeta_{p^j}-1\). The polynomial \(\Phi_{p^j}(1+t)\) is Eisenstein, so \(O_j\) is a DVR with uniformizer \(t_j\) and \(p\) has valuation \(e_j\); see [local-field notes on cyclotomic ramification](https://math.berkeley.edu/~ltomczak/notes/Mich2022/LF_Notes.pdf#page=31). At \(j=0\), put \(O_0=\mathbf Z_p\), \(t_0=0\). Let \(P_j\) be the two projections of \(\Lambda\) to the rational components. They are free \(O_j\)-modules, because the projected action of \(T\) makes each a torsion-free module over that DVR. Write \(I_j\) for \(\Lambda\) intersected with the respective component. Since the projection maps onto \(P_j\), the lattice is exactly the pullback of its two projections over the canonically isomorphic quotients \(P_b/I_b\) and \(P_a/I_a\). Explicitly, two projected values come from the same lattice element if and only if their classes match under the isomorphism.

The upper polynomial \(\Phi_{p^a}(T)\) acts as \(p\) on \(P_b\) and as zero on \(P_a\); hence \(pP_b\subseteq I_b\). The lower polynomial \(\Phi_{p^b}(T)\) acts as zero on \(P_b\) and has valuation \(e_b\) on \(P_a\). For \(b>0\) the latter follows by taking the ratio \((\zeta_{p^a}^{p^b}-1)/(\zeta_{p^a}^{p^{b-1}}-1)\), whose numerator and denominator have respective valuations \(p^b,p^{b-1}\). For \(b=0\) use \(T-1\), of valuation 1. Thus \(t_a^{e_b}P_a\subseteq I_a\). The common quotient is an \(\mathbf F_p[t]/t^{e_b}\)-module, with \(t=T-1\). It decomposes as a sum of cyclic modules \(\mathbf F_p[t]/t^\ell\). These lengths are intrinsic and at most \(e_b\).

Choose bases of the two free projections lifting these same cyclic generators and extend with elements mapping to zero. To see that the extension is possible, reduce a projection modulo its uniformizer: the chosen generators lift a basis of the common quotient modulo \(t\). Remaining residue basis vectors can be chosen in the kernel of this residue map. Their images lie in \(t\) times the quotient, so one may correct any such lift by a uniformizer multiple to make its image zero without changing the residue basis (for \(b=0\) already \(t=0\) in the quotient). Nakayama gives a basis. Thus each common summand gives precisely the lattice of pairs \((x,y)\in O_b\oplus O_a\) identified modulo \(t^\ell\), and the other coordinates are unglued. Conversely, each such pair defines a \(T\)-stable pullback.

## Reduction of a glued pair

For \(b>0\) the pair is generated as a \(\mathbf Z_p[T]\)-module by \(g=(1,1)\) and \(h=(t_b^\ell,0)\): subtract a polynomial in \(T\) applied to \(g\) to kill the second coordinate, then divide the first by \(t_b^\ell\). We have \(\Phi_{p^b}(T)h=0\) and \(\Phi_{p^a}(T)g=(p,0)\). Modulo \(p\) these give
\[
  t^{e_b}h=0,\qquad
  t^{e_a}g=\bar v(t)t^{e_b-\ell}h
\]
with \(\bar v(0)\ne0\), since \(p/t_b^{e_b}\) is a unit. The two relations present the whole reduced space: their determinant has degree \(e_a+e_b\) and the actual space has that dimension. The Smith invariants at \(t\) have exponents \(e_b-\ell,e_a+\ell\). For \(b=0\) the only seam has \(\ell=1\); use \(h=(p,0)\), giving \(t h=0,\ t^{e_a}g=h\) and one block of size \(e_a+1\).

In characteristic \(p\), \((I+N)^{p^k}=I+N^{p^k}\). The largest block therefore gives the order as stated. At \(p=2\), reduction modulo 4 detects \(T^{2^{a-1}}\ne I\) by projecting onto the top type, where this power of \(T\) is multiplication by \(-1\). This quotient argument uses the projected lattice, so it holds regardless of the seam. The dyadic difference between pure and glued phases is not a choice of phase notation: it is a Jordan invariant of the actual integral comparison space.

## Replay

Directly built the integral pair bases and reduced their multiplication matrices on 52 choices of \(p=2,3,5,7\), two depths and seam lengths (upper depth at most 3, \(e_a\le55\)). In a polynomial uniformizer basis each of the \(\ell\) low-degree coefficients is matched mod \(p\). The basis contains one lifted vector for every upper coefficient, paired with the corresponding lower coefficient when its index is below \(\ell\), plus lower-only vectors in which the first \(\ell\) axes are multiplied by \(p\). Multiplication by \(T-1\) uses the shifted cyclotomic polynomials, dividing the lower-only coordinates by \(p\) where prescribed. All 951 finite-field ranks of powers agreed with the two Jordan lengths above.
