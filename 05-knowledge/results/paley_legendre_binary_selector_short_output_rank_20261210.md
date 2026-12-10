# A binary input mark needs its full output modulus

December 10, 2026. [The binary-selector repair](https://github.com/eliottcassidy2000/math/commit/c3fe47361508f2eeece51de4dcea17da426a2992) tags each weight with one bit that separates antipodes. The tagged sum, however, cannot itself be shortened by even one output bit if it is to decode *every* multiplicity list. Here is the exact free-rank loss for every shorter output. It is independent of which antipodal selector is chosen.

Put \(Q=2^m\ge8,\ H=Q/2\). Fix any binary \(f\) with \(f(w+H)=1-f(w)\). Observe \(W=\sum w_iT_i\) and \(U=\sum T_i\) mod \(Q\), and the marked sum \(B=\sum f(w_i)T_i\) only mod \(2^k\), where \(1\le k\le m\), in the independent Haar scalar model. Put \(L=2^{m-k}\); available mixed Fourier frequencies \((a,b,c)\) for \((W,U,B)\) have \(c\in L\mathbf Z/Q\).

On **fully occupied** support, the rank of all nonzero log-squared-magnitude readings as linear forms in the \(Q\) multiplicities is
\[
 \begin{cases}
 H,&k=1,\\
 Q-L+1,&2\le k\le m.
 \end{cases}
\]
For \(k\ge2\) the kernel consists exactly of transfers between opposite colors in each antipodal pair, constant on each low-label class mod \(L\), with zero sum over the pairs. For \(k=1\) all antipodal transfers are in the magnitude kernel. Multiplying any integral transfer in this kernel by eight erases *every* remaining phase difference and preserves every zero, so for \(k<m\) genuine distinct full laws collide on even fully occupied support. At \(k=m\) the same magnitude decoder works on every support, including sparse ones.

## Lower rank bound: anchors can move independently within a low class

Index antipodal pairs by their label \(r\bmod H\), and write \(p_r\) for the weight in color zero and \(p_r+H\) for the other (mod \(Q\)). Let \(M_0(r),M_1(r)\) be the two multiplicities. For \(a=1,c=-H,b=-p_u\), both entries of any pair contribute the same argument \(p_r-p_u\), which is never a half-period. These rows give the trie distance matrix on the \(H\) projected labels, applied to the pair totals. The matrix is invertible by the [nested-cut argument](https://github.com/eliottcassidy2000/math/commit/0fa5461f76ebaf820b36143555839eeae79e2cd0). Thus there are at least \(H\) directions, and any further kernel vector is an opposite-color transfer \(d(r),-d(r)\).

More generally choose
\[
   a=1,\quad b=-p_u,\quad c=p_u-p_v-H
\]
to put anchors \(u,v\) in the two colors respectively. This is allowed precisely when \(u\equiv v\bmod L\); all the resulting arguments again avoid half-period. On a transfer vector these rows measure \(F(u)-F(v)\), where \(F\) is the same distance matrix applied to \(d\). That matrix commutes with translations on \(\mathbf Z/H\) and is invertible, hence preserves the block-constant subspace in both directions. It follows that \(d\) is constant on classes mod \(L\). For \(k\ge2\) the frequency \(a=b=0,c=Q/4\) extracts the color-one total because one argument is 0 and the other has nonzero conductor-four magnitude. Hence \(\sum_r d(r)=0\). The dimensions left are at most \(H\) when \(k=1\), and \(L-1\) otherwise.

## Upper rank bound: fully masked rows cannot see those transfers

For \(a\ne0\) even, say \(v_2(a)=t\), each color runs over all multiples of \(2^t\) before adding its respective intercept \(b\) or \(b+c\), since its weights are a transversal mod \(H\). If the row survives, neither intercept is divisible by \(2^t\). Every argument in a color then has the same valuation, so its magnitude is constant in that color. The same constant-in-color conclusion holds for \(a=0\). This kills every zero-sum transfer. If \(k=1\), available \(c\) is 0 or \(H\), and the two colors have the same magnitude in any surviving such row: for even nonzero \(a\) the intercepts have the same valuation below \(t\), while for \(a=0\) a surviving half-period shift preserves magnitude. Hence these rows kill all transfers at \(k=1\).

For \(a\) odd, fix a low-label class \(r_0\bmod L\). The arguments in either color lie in the same residue \(a r_0+b\bmod L\), because \(c\) is divisible by \(L\). If it is nonzero, all these arguments have identical valuation. If it is zero, divide the arguments by \(L\): in each color they are a transversal of the antipodal pairs modulo \(2^k\). In a surviving row both transversals avoid the forbidden midpoint, so both select zero in its pair. On every other antipodal pair the two magnitudes are identical. Thus the within-class sum of log magnitudes is exactly equal for the two colors. Any transfer constant on the class gives zero. This works at \(k=1\) as every class is a single antipodal pair. It proves the sharp rank upper bound.

When a kernel transfer is scaled by eight, all nonzero Fourier coefficients retain their phases (eighth roots of unity) as well as magnitudes; zeros are fixed by support. Start with large positive multiplicity in each slot to realize the two lists. For example at \(k=m-1\) use transfers \(+8\) in each even low label and \(-8\) in each odd low label. This gives unequal lists with the same joint law even though only *one* output bit of the binary mark was dropped. Finite rank computations for the top-bit selector at \(Q=8,16,32,64\) give the stated ranks at every \(k\); the proof permits all antipodal binary selectors.
