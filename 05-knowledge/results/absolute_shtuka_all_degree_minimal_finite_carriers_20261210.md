# Minimal finite carriers for every tensor power of a joint Artin mark

December 10, 2026. Extend the [rank-ten two-step carrier](fermat_absolute_shtuka_minimal_joint_habiro_carrier_20261210.md) to every degree. Let \(P\ne1\) be a finite \(p\)-group, \(k=\mathbb F_p\), \(q=|P|\), \(A=k[P]\), \(M=A/kN\) with \(N\) the norm, and \(j:M[-1]\to k\) the fibre-to-unit class. For every \(n\ge0\), write \(C_n=\Omega^{-n}k\) using **minimal** injective hulls, \(d_n=\dim C_n\), \(b_n=\dim_kH^n(P,k)\). Then
\[
 d_0=1,\quad d_{n+1}=qb_n-d_n,\qquad
 \sum_{n\ge0}d_n t^n=\frac{1+qt\sum_{n\ge0}b_nt^n}{1+t}.
\]
There is a single explicit Yoneda class with source \(C_n[-n]\) equivalent to \(j^{\otimes n}\) in both directions, so the compression survives exact symmetric monoidal pullback. No smaller ordinary module in the finite source can carry a factorization. These assertions still say nothing about whether the obstruction vanishes after an analytic Habiro pullback.

## Construction and sharpness

The algebra \(A\) is local self-injective. For each \(n\), minimality of the cosyzygy gives no projective summand. Its socle has dimension \(b_n\): for \(n>0\), any map \(k\to C_n\) factoring through a free module is zero, because its image would be a norm element. A nonzero norm element \(Nv\) implies the map \(A\to C_n\), \(a\mapsto av\), is injective (every nonzero left ideal contains the socle), hence splits, contradiction. Thus ordinary invariants equal the stable Hom from \(k\), which equals \(\operatorname{Ext}^n(k,k)\) by shifting. For \(n=0\) the socle is one-dimensional directly. The injective hull is therefore \(A^{b_n}\), giving the recurrence. Its sequence of short exact quotients splices to a specified extension \(\theta_n:C_n[-n]\to k\).

For any nonprojective carrier \(C_n\), tensor the norm inclusion by \(C_n\). The resulting injection into \(A\otimes C_n\) lands in a free module (diagonal action untwists). Extend the injection across the injective hull \(C_n\hookrightarrow A^{b_n}\); the extension is injective because the hull is essential and it splits because the hull is injective. Consequently the quotient \(M\otimes C_n\) splits as \(C_{n+1}\) and a free complement, with the corresponding short exact extension zero on the free summand. Induct from \(C_0=k\): \(M^{\otimes n}\simeq C_n\oplus A^{((q-1)^n-d_n)/q}\), and \(j^{\otimes n}\) is exactly \(\theta_n\) on \(C_n\), zero on the free complement. Both inclusion and projection are actual derived maps, so comparison survives even if free modules cease to be projective after pullback.

As in degree two, \(C_n\) is indecomposable: its stable class is an invertible shift of \(k\), whose stable endomorphism ring is \(k\), and \(C_n\) has no projective summand. The class \(\theta_n\) is invertible in the stable category after shifting. If the original class factors through \(V[-n]\), \(C_n\) is a stable retract of \(V\). A representative composite differs from the identity by an endomorphism factoring through projectives, necessarily a nonunit. The local endomorphism ring of \(C_n\) makes the composite a unit. Thus \(C_n\) is an actual summand of \(V\). This proves minimality in each degree, not just minimality for one chosen resolution.

Two compatibility formulas are useful. Tensoring the compressed sources gives
\[
 C_n\otimes C_m\simeq C_{n+m}\oplus A^{(d_nd_m-d_{n+m})/q},
\]
where the product class is zero on the free summand. For a nontrivial subgroup \(H\subset P\), restriction of the degree-\(n\) carrier splits as \(C_n(H)\) and a free \(k[H]\)-module: restricting a hull resolution remains injective but can acquire removable pieces. The restricted class is the subgroup class on that piece. These are statements about a finite group representation, not an assertion that a collection of cyclic restrictions detects the analytic joint class.

## Elementary abelian example

For \(P=(C_p)^r\), the tensor of the \(r\) periodic rank-one resolutions gives \(b_n=\binom{n+r-1}{r-1}\). This yields
\[
 d_n=(-1)^n+q[t^{n-1}]\frac1{(1-t^2)(1-t)^{r-1}}\quad(n\ge1).
\]
For two cubic marks this is \(d_n=9\lfloor(n+1)/2\rfloor+(-1)^n\): ranks \(1,8,10,17,19,26,\dots\), while the uncompressed dimensions are \(8^n\). In rank \(r\ge2\) the leading growth is \(q n^{r-1}/(2(r-1)!)\). The growth degree is thus set by the number of marked axes, not the original tensor dimension.
