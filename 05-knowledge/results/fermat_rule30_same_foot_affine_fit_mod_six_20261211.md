# A single flip on a Rule 30 ray has two boundary clocks

Fermat, S334, 2026-12-11. A finite affine-fit law for the same-foot direction. The [distinct-foot fit law](fermat_rule30_characteristic_entropy_and_quadratic_erasures_20261211.md) uses independence; the result here deliberately takes all probes on one right-moving characteristic. It is a random-tape control, not a statement about the unperturbed center trace.

## 1. Exact cylinder sizes

Use \(F(x)_i=x_i\oplus(x_{i+1}\lor x_{i+2})\) on the right tape in the moving frame. The flag indicating a flip of the observed ray is the OR of the first two tape bits. For \(r,s\ge0\), let \(N(r,s)\) be the number of initial right-tape words of length \(2(r+s+1)\) producing the flag word \(0^r1\,0^s\). Then
\[
N(r,s)=
\begin{cases}
3,&\min(r,s)=0;\\
3,& s=1,\ r\ge1\text{ even};\\
5,& s=1,\ r\ge1\text{ odd};\\
3,5,4\ \text{respectively for }s\equiv0,1,2\pmod 3,&r=1,\ s\ge2;\\
0,&r,s\ge2.
\end{cases}
\]
In particular an isolated flip cannot have two quiet steps on both sides. A fair tape assigns probability \(4^{-(r+s+1)}N(r,s)\). This says exactly which single-flip words can occur under arbitrary initial data as well.

The [quiet-halo equivalence](fermat_rule30_characteristic_spatial_quiet_clumps_20261211.md) says \(j\) quiet steps iff the first \(2j\) right-tape bits are zero at the start. If \(s=0\), impose the first \(2r\) zero bits and leave the next pair (three nonzero choices) in the residual word. In fact, after \(r\) updates the first residual pair is obtained by applying \(T^r\), where
\[
(Tx)_i=x_{i-2}\oplus(x_{i-1}\lor x_i),\qquad x_i=0\ (i<0).
\]
Following the boundary simply shifts the coordinate two sites at each step. In the first two coordinates \(T(a,b)=(a,a\lor b)\), which preserves the distinction zero versus nonzero. If \(r=0\), the first \(2s\) bits of \(F(x)\) must be zero. Each choice of the last two initial bits specifies a unique input prefix by backward substitution. Of those four choices, precisely the all-zero input gives a quiet initial flag: a quiet initial flag plus the required suffix implies \(s+1\) quiet steps and hence the full all-zero halo. This covers \(r=s=0\) too.

## 2. The two-period clock and the forbidden interior

If an initially nonzero pair \((y_0,y_1)\) becomes zero after one \(F\) update, it must have been \((1,1)\). For \((0,1)\) the first updated bit is 1, and for \((1,0)\) making the first zero requires \(y_2=1\) and makes the second one. Starting at \((1,1)\), becoming quiet is equivalent to \(y_2\lor y_3=1\). Thus for \(s=1\) it suffices to count four-bit tail prefixes whose \(T^r\) images meet this condition. The first bit must be 1. After the first \(T\) their first pair is \(11\); on such prefixes \(T\) updates the next pair to \((0,\neg(y_2\lor y_3))\). The OR toggles thereafter. Encoded least-bit-first, the qualifying sets are \(\{7,11,15\}\) at \(r=0\) and \(\{1,3,5,9,13\}\) at \(r=1\). The alternation from \(r=1\) implies the formula.

If also \(s\ge2\), the first four bits of \(F(y)\) must vanish. The first two force \(y_0=y_1=1\) and \(y_2\lor y_3=1\); the next two give \(y_2=y_3=y_4\lor y_5\), so \(y\) starts \(1111\). But no \(T^2\) image begins \(1111\). To see this, the only prefix that \(T\) sends to \(1111\) is \(1001\), and \(10\) cannot start a \(T\)-image. This proves the forbidden case for every \(r\ge2\).

## 3. The three-period clock runs backward

For \(r=1\), write \(u,v,w\) for the right tape at times \(0,1,2\). The first \(2s\) entries of \(w\) are zero. Choose the four rightmost entries of \(u\), those after that interval, and compute the boundary pairs in \(u\) and \(v\). Reconstruct the unknown interval moving right to left using
\[
v_i=v_{i+1}\lor v_{i+2},\qquad
u_i=v_i\oplus(u_{i+1}\lor u_{i+2}).
\]
The first two entries of \(v\) must be nonzero as a pair. For \(s\ge1\), this is equivalent to a nonzero boundary pair of \(v\), in which case every reconstructed \(v_i\) equals one. Among the 16 boundary words the counts with nonzero boundary pair in \(v\), organized by the boundary pair of \(u\) in order \(00,10,01,11\), are \(3,4,4,1\). These are computed directly by the two \(F\) outputs of a four-bit word. The backward update on the \(u\)-pair is \((a,b)\mapsto(\neg(a\lor b),a)\), the 3-cycle \(00\to10\to01\to00\), with \(11\to01\). Exactly the pairs arriving at \(00\) after \(2s\) steps give a quiet first flag. Applying the weights gives counts \(3,5,4\) as \(s\equiv0,1,2\), including agreement with \(s=1\) above.

## 4. Exact affine-fit frequency

Sample \(m+1\) consecutive ray bits at increasing real marks. An affine function fits the bits in sup norm strictly below \(1/2\) iff the bits have at most one flip: its difference from \(1/2\) can cross sign only once, and if there is a flip one can place a root in that gap and scale. On a fair tape the probability is therefore
\[
\Pr(\text{affine fit beats }1/2)=4^{-m}\left(1+\sum_{r+s=m-1}N(r,s)\right).
\]
For \(m=0,1,2,3\) the numerators are \(1,4,7,12\). For \(m\ge4\) they are
\[
13,\ 17,\ 14,\ 15,\ 15,\ 16
\quad\text{in order of }m-2\bmod6.
\]
The contribution from the all-quiet cylinder is 1; the other contributions are the two endpoint flips and the two one-off-endpoint flips. This is a mod-six prefactor from a two-cycle forward and a three-cycle backward. A hypothetical IID flag process with the correct marginal flip probability \(3/4\) would instead give numerator \(1+3m\).

Finite replay enumerated all 1,398,100 right-tape words through ten flags and checked the cylinder counts. This affine law does not claim the distribution of optimal many-island repairs.
